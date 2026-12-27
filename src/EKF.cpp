//
// Created by Or Salmon on 22/06/18.
//

#include "EKF.h"

namespace EKF_INS {
EKF::EKF() : Q_(15, 15), R_(6, 6), H_(6, 15), is_running_(false), use_azimuth_alignment_(true) {
  try {
    console_sink_ = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();
    console_sink_->set_level(spdlog::level::info);
    console_sink_->set_pattern("[%^%l%$] %v");

    file_sink_ = std::make_shared<spdlog::sinks::rotating_file_sink_mt>("ekf_ins.log", 1048576 * 5, 3);
    file_sink_->set_level(spdlog::level::trace);
    file_sink_->set_pattern("%+");

    logger_ = std::make_unique<spdlog::logger>("ekf_ins_logger", spdlog::sinks_init_list{console_sink_, file_sink_});
    logger_->set_level(spdlog::level::debug);
    logger_->flush_on(spdlog::level::debug);

    logger_->info("Logging session has started");
  }
  catch (const spdlog::spdlog_ex &ex) {
    std::cout << "Log initialization failed: " << ex.what() << std::endl;
  }
  tracker_ = std::make_unique<EKF_INS::Tracking>(use_azimuth_alignment_);

  // Initializing default Q matrix
  Eigen::VectorXd q_diag(15);
  q_diag << 0.01, 0.01, 0.01, 0.5, 0.5, 0.1, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3;
  Q_ = q_diag.asDiagonal();
  tracker_->setQMatrix(Q_);

  // Initializing default R matrix
  Eigen::VectorXd r_diag(6);
  r_diag << 2.0e-9, 2.0e-9, 64.0,    // position: lat(rad²) σ=5m, lon(rad²) σ=5m, alt(m²) σ=8m
             0.09,   0.09,   0.25;    // velocity: vN(m/s)² σ=0.3, vE(m/s)² σ=0.3, vD(m/s)² σ=0.5
  R_ = r_diag.asDiagonal();

  H_.setZero();
  H_.topLeftCorner(6, 6).setIdentity();
}

void EKF::updateWithInertialMeasurement(Eigen::Vector3d data, EKF_INS::Type type) {
  if (!is_running_) {
    logger_->warn("EKF::updateWithInertialMeasurement - EKF not running yet");
    return;
  }
  switch (type) {
    case ACCELEROMETER:
      tracker_->updateTrackingWithAccelerometer(data);
      break;
    case GYRO:
      tracker_->updateTrackingWithGyro(data);
      break;
    default:
      logger_->error("EKF::updateWithInertialMeasurement - Can't accept this kind of measurement!");
  }
  ins_navigation_state_ = tracker_->getNavigationState();
  ins_error_state_ = tracker_->getErrorState();
  ins_error_state_covariance_ = tracker_->getErrorStateCovariance();
  logger_->info("EKF::updateWithInertialMeasurement - p_n: {} v_n: {} T_n: {}",
                std::get<0>(ins_navigation_state_).transpose(),
                std::get<1>(ins_navigation_state_).transpose(),
                EKF_INS::Utils::toEulerAngles(std::get<2>(ins_navigation_state_)).transpose());
  // Set the most update state to provide
  {
    std::lock_guard<std::mutex> lock(state_mutex_);
    current_navigation_state_ = ins_navigation_state_;
    current_error_state_ = ins_error_state_;
    current_state_covariance_ = ins_error_state_covariance_;
  }
}

bool EKF::updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data) {
  if (!is_running_) {
    logger_->warn("EKF::updateWithGPSMeasurements - EKF not running yet");
    return false;
  }
  if (gps_data.empty()) {
    logger_->warn("EKF::updateWithGPSMeasurements - Got empty GPS data");
    return false;
  }

  // Refresh the cached state/covariance/error-state from the tracker before
  // computing this correction. The caches above are refreshed only during
  // IMU propagation, but a previous correction since the last propagation
  // (GPS update then ZUPT pseudo-update on one row) writes the tracker
  // directly — without this refresh the second correction would compute its
  // innovation and Kalman gain against the pre-first-correction state and
  // P (measured: stale P_pos ~11 rad² instead of the post-GPS ~R_pos gave
  // the ZUPT a large position gain with velocity cross-terms → ~200 m
  // position push per row → the --zupt position teleport). When no
  // correction happened since the last refresh these are the same reads —
  // behavior is bit-identical (no-regret).
  ins_navigation_state_ = tracker_->getNavigationState();
  ins_error_state_ = tracker_->getErrorState();
  ins_error_state_covariance_ = tracker_->getErrorStateCovariance();

  // Arrange gps data in error state manner
  auto gps_data_mean = Utils::calcMeanVector(gps_data);
  logger_->debug("EKF::updateWithGPSMeasurements - gps_data_mean: {}", gps_data_mean.transpose());
  Eigen::VectorXd pos_vel_state(6);
  pos_vel_state << std::get<0>(ins_navigation_state_), std::get<1>(ins_navigation_state_);
  logger_->debug("EKF::updateWithGPSMeasurements - pos_vel_state: {}", pos_vel_state.transpose());

  double vel = std::sqrt(pos_vel_state(3) * pos_vel_state(3) + pos_vel_state(4) * pos_vel_state(4));
  bool is_vel_higher_than_threshold = vel >= velocity_threshold_;

  // Calculate measurement vector
  Eigen::VectorXd z = pos_vel_state - gps_data_mean;

  // Azimuth alignment: force-inject the heading error as the difference
  // between the DCM-derived yaw and the course derived from the state's
  // horizontal velocity (course is indirectly GPS-corrected through the
  // velocity updates).
  bool inject_heading = false;
  if (is_vel_higher_than_threshold && use_azimuth_alignment_) {
    double course_heading = std::atan2(pos_vel_state(4), pos_vel_state(3));
    double ins_heading = Utils::yawFromDcm(std::get<2>(ins_navigation_state_));
    z_heading_ = std::remainder(ins_heading - course_heading, 2.0 * M_PI);
    logger_->debug("vel: {} course_heading: {} ins_heading: {} z_heading_: {}", vel, course_heading, ins_heading, z_heading_);

    // Ambiguity guard: if course and heading disagree by more than ~90°,
    // the difference is almost certainly a 180° flip (Euler branch noise
    // or a genuinely wrong course), not a legitimate correction — do not
    // inject, keep the Kalman-corrected yaw error instead.
    if (std::abs(z_heading_) > M_PI / 2.0) {
      logger_->warn("Azimuth alignment blocked: heading/course disagree by {:.1f}° "
                    "(ins: {:.1f}°, course: {:.1f}°) — no heading injection",
                    std::abs(z_heading_) * 180.0 / M_PI, ins_heading * 180.0 / M_PI,
                    course_heading * 180.0 / M_PI);
      inject_heading = false;
    } else {
      inject_heading = true;
    }
  }
  logger_->debug("EKF::updateWithGPSMeasurements - z: {}", z.transpose());

  // Calculate Kalman gain
  Eigen::MatrixXd P = ins_error_state_covariance_;
  logger_->debug("EKF::updateWithGPSMeasurements - ins_error_state_covariance:\n{}", ins_error_state_covariance_);
  Eigen::MatrixXd S = H_ * P * H_.transpose() + R_;

  // Chi-square innovation gating: reject GPS measurements with excessive innovation
  {
    double mahalanobis_sq = z.transpose() * S.llt().solve(z);
    constexpr double chi_sq_threshold_6dof = 18.0;  // χ²(6) at 99.38% CL
    if (mahalanobis_sq > chi_sq_threshold_6dof) {
      logger_->warn("GPS innovation rejected: d²={:.1f} > threshold={:.1f}",
                    mahalanobis_sq, chi_sq_threshold_6dof);
      return false;  // skip measurement entirely — do not apply correction
    }
  }

  Eigen::MatrixXd K = P * H_.transpose() * S.inverse();
  logger_->debug("EKF::updateWithGPSMeasurements - K:\n{}", K);

  // Correction step
  fixed_error_state_ = ins_error_state_ + K * (z - H_ * ins_error_state_);
  logger_->debug("EKF::updateWithGPSMeasurements - fixed_error_state: {}", fixed_error_state_.transpose());
  fixed_error_state_covariance_ = (Eigen::Matrix<double, 15, 15>::Identity() - K * H_) * P;
  // Position correction
  std::get<0>(fixed_navigation_state_) = std::get<0>(ins_navigation_state_) - fixed_error_state_.segment<3>(0);
  // Velocity correction
  std::get<1>(fixed_navigation_state_) = std::get<1>(ins_navigation_state_) - fixed_error_state_.segment<3>(3);
  Eigen::Vector3d epsilon_n = fixed_error_state_.segment<3>(6);
  if (inject_heading) {
    epsilon_n(2) = z_heading_;
  }
  Eigen::Matrix3d E_n;
  Utils::toSkewSymmetricMatrix(E_n, epsilon_n);
  double theta = epsilon_n.norm();
  Eigen::Matrix3d R_correction;
  if (theta < 1e-12) {
    R_correction = Eigen::Matrix3d::Identity() - E_n;
  } else {
    // exp(-[ε×]) = I - sin(θ)/θ·[ε×] + (1-cos(θ))/θ²·[ε×]²
    double st = std::sin(theta) / theta;
    double ct = (1.0 - std::cos(theta)) / (theta * theta);
    R_correction = Eigen::Matrix3d::Identity() - st * E_n + ct * (E_n * E_n);
  }
  std::get<2>(fixed_navigation_state_) = R_correction * std::get<2>(ins_navigation_state_);

  logger_->debug("updateWithGPSMeasurements - error_state: \n{}", fixed_error_state_.transpose());

  // Reset step
  tracker_->error_state_ptr_->resetErrorState();
  tracker_->navigation_state_ptr_->setState(std::get<0>(fixed_navigation_state_),
                                            std::get<1>(fixed_navigation_state_),
                                            std::get<2>(fixed_navigation_state_));
  tracker_->error_state_covariance_ptr_->setPMatrix(fixed_error_state_covariance_);
  logger_->info("updateWithGPSMeasurements - p_n: {} v_n: {} T_n: {}",
                std::get<0>(fixed_navigation_state_).transpose(),
                std::get<1>(fixed_navigation_state_).transpose(),
                EKF_INS::Utils::toEulerAngles(std::get<2>(fixed_navigation_state_)).transpose());
  // Set the most update state to provide
  {
    std::lock_guard<std::mutex> lock(state_mutex_);
    current_navigation_state_ = fixed_navigation_state_;
    current_error_state_ = fixed_error_state_;
    current_state_covariance_ = fixed_error_state_covariance_;
    azimuth_ = Utils::yawFromDcm(std::get<2>(fixed_navigation_state_));
  }
  return true;  // correction applied — all offered measurements passed the gate
}

bool EKF::updateWithZuptVelocity(Eigen::Vector3d velocity, const Eigen::Matrix3d &R_velocity) {
  if (!is_running_) {
    logger_->warn("EKF::updateWithZuptVelocity - EKF not running yet");
    return false;
  }

  // Refresh the cached state/covariance/error-state from the tracker — the
  // same entry refresh updateWithGPSMeasurements performs: ZUPT follows the
  // row's GPS correction and must compute its innovation and Kalman gain
  // against the post-GPS state and P. When no correction happened since the
  // last IMU propagation these are the same reads (no-regret).
  ins_navigation_state_ = tracker_->getNavigationState();
  ins_error_state_ = tracker_->getErrorState();
  ins_error_state_covariance_ = tracker_->getErrorStateCovariance();

  // H selects ONLY the velocity error states (rows 3..5): the measurement
  // carries no position and no attitude information, so neither the 6-DOF
  // GPS gate nor the position block participates in this update.
  Eigen::Matrix<double, 3, 15> H = Eigen::Matrix<double, 3, 15>::Zero();
  H.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();

  // z = state − measurement (same convention as updateWithGPSMeasurements);
  // at a stop the measurement is the zero NED velocity.
  Eigen::Vector3d z = std::get<1>(ins_navigation_state_) - velocity;
  logger_->debug("EKF::updateWithZuptVelocity - z: {}", z.transpose());

  Eigen::MatrixXd P = ins_error_state_covariance_;
  Eigen::Matrix3d S = H * P * H.transpose() + R_velocity;

  // Fail-closed chi-square innovation gating at 3 DOF: 12.84 = chi^2(3)
  // at 99.50% CL — the same per-block threshold the app's diagnostics use
  // (GATE_CHI2_3DOF in fusion_internals.h), so one 3-DOF number is in
  // effect everywhere. The 6-DOF GPS threshold (18.0, chi^2(6) at 99.38%
  // CL) does not apply: this gate has 3 DOF, not 6. Fail closed: a
  // non-positive-definite S (diverged P) or a non-finite statistic (NaN
  // state/measurement) must never reach the correction — `NaN > threshold`
  // is false, so the finiteness check below is load-bearing.
  Eigen::LLT<Eigen::Matrix3d> llt(S);
  if (llt.info() != Eigen::Success) {
    logger_->warn("ZUPT innovation rejected: S not positive definite "
                  "(diverged covariance) — update skipped");
    return false;
  }
  double mahalanobis_sq = z.transpose() * llt.solve(z);
  constexpr double chi_sq_threshold_3dof = 12.84;  // chi^2(3) at 99.50% CL
  if (!std::isfinite(mahalanobis_sq) || mahalanobis_sq > chi_sq_threshold_3dof) {
    logger_->warn("ZUPT innovation rejected: d²={:.1f} > threshold={:.1f} "
                  "(or non-finite) — update skipped",
                  mahalanobis_sq, chi_sq_threshold_3dof);
    return false;  // skip measurement entirely — do not apply correction
  }

  // Kalman gain solved from the gate's own factorization, no explicit
  // inverse: K = P·Hᵀ·S⁻¹ = (S⁻¹·H·P)ᵀ (S symmetric). The LLT already
  // validated S above.
  Eigen::Matrix<double, 3, 15> S_inv_HP = llt.solve(H * P);
  Eigen::MatrixXd K = S_inv_HP.transpose();

  // Correction step — same structure as the GPS update, minus the azimuth
  // force-injection: a zero-velocity measurement carries no heading/course
  // information (z_heading_ is not touched).
  fixed_error_state_ = ins_error_state_ + K * (z - H * ins_error_state_);
  fixed_error_state_covariance_ = (Eigen::Matrix<double, 15, 15>::Identity() - K * H) * P;
  // Position correction (cross-covariance only — H never selects δp)
  std::get<0>(fixed_navigation_state_) = std::get<0>(ins_navigation_state_) - fixed_error_state_.segment<3>(0);
  // Velocity correction
  std::get<1>(fixed_navigation_state_) = std::get<1>(ins_navigation_state_) - fixed_error_state_.segment<3>(3);
  // Attitude correction through the δv/ε cross-correlation
  Eigen::Vector3d epsilon_n = fixed_error_state_.segment<3>(6);
  Eigen::Matrix3d E_n;
  Utils::toSkewSymmetricMatrix(E_n, epsilon_n);
  double theta = epsilon_n.norm();
  Eigen::Matrix3d R_correction;
  if (theta < 1e-12) {
    R_correction = Eigen::Matrix3d::Identity() - E_n;
  } else {
    // exp(-[ε×]) = I - sin(θ)/θ·[ε×] + (1-cos(θ))/θ²·[ε×]²
    double st = std::sin(theta) / theta;
    double ct = (1.0 - std::cos(theta)) / (theta * theta);
    R_correction = Eigen::Matrix3d::Identity() - st * E_n + ct * (E_n * E_n);
  }
  std::get<2>(fixed_navigation_state_) = R_correction * std::get<2>(ins_navigation_state_);

  // Reset step
  tracker_->error_state_ptr_->resetErrorState();
  tracker_->navigation_state_ptr_->setState(std::get<0>(fixed_navigation_state_),
                                            std::get<1>(fixed_navigation_state_),
                                            std::get<2>(fixed_navigation_state_));
  tracker_->error_state_covariance_ptr_->setPMatrix(fixed_error_state_covariance_);
  logger_->info("updateWithZuptVelocity - p_n: {} v_n: {} T_n: {}",
                std::get<0>(fixed_navigation_state_).transpose(), std::get<1>(fixed_navigation_state_).transpose(),
                EKF_INS::Utils::toEulerAngles(std::get<2>(fixed_navigation_state_)).transpose());
  // Set the most update state to provide
  {
    std::lock_guard<std::mutex> lock(state_mutex_);
    current_navigation_state_ = fixed_navigation_state_;
    current_error_state_ = fixed_error_state_;
    current_state_covariance_ = fixed_error_state_covariance_;
    azimuth_ = Utils::yawFromDcm(std::get<2>(fixed_navigation_state_));
  }
  return true;  // correction applied — the 3-DOF gate passed
}

Eigen::VectorXd EKF::getErrorState() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return current_error_state_;
}

std::tuple<Eigen::Vector3d, Eigen::Vector3d, Eigen::Matrix3d> EKF::getNavigationState() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return current_navigation_state_;
}

Eigen::MatrixXd EKF::getErrorStateCovariance() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return current_state_covariance_;
}

Eigen::Vector3d EKF::getPositionState() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return std::get<0>(current_navigation_state_);
}

Eigen::Vector3d EKF::getVelocityState() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return std::get<1>(current_navigation_state_);
}

Eigen::Matrix3d EKF::getOrientationState() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return std::get<2>(current_navigation_state_);
}

double EKF::getAzimuth() {
  std::lock_guard<std::mutex> lock(state_mutex_);
  return azimuth_;
}

void EKF::setQMatrix(const Eigen::MatrixXd &Q) {
  Q_ = Q;
  tracker_->setQMatrix(Q_);
}

void EKF::setRMatrix(const Eigen::MatrixXd &R) { R_ = R; }

void EKF::setInitialCovariance(const Eigen::MatrixXd &P0) {
  tracker_->error_state_covariance_ptr_->setPMatrix(P0);
}

void EKF::setForcedDt(double dt_s) { tracker_->setForcedDt(dt_s); }

void EKF::setCovarianceDt(double dt_s) { tracker_->setCovarianceDt(dt_s); }

void EKF::setInitialState(Eigen::Vector3d p_0, Eigen::Vector3d v_0, Eigen::Matrix3d T_0) {
  tracker_->setNavigationInitialState(p_0, v_0, T_0);
  {
    std::lock_guard<std::mutex> lock(state_mutex_);
    current_navigation_state_ = std::make_tuple(p_0, v_0, T_0);
  }
}

void EKF::start() {
  is_running_ = true;
}
} // namespace EKF_INS