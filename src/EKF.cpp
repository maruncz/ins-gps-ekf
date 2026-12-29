//
// Created by Or Salmon on 22/06/18.
//

#include "EKF.h"
#include <cmath>
#include <limits>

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
  } catch (const spdlog::spdlog_ex &ex) {
    std::cout << "Log initialization failed: " << ex.what() << std::endl;
  }
  tracker_ = std::make_unique<EKF_INS::Tracking>(use_azimuth_alignment_);

  // Initializing default Q matrix. Units (fix-plan step 4, defect 2):
  // continuous-time spectral densities in ERROR-STATE UNITS — the δp
  // lat/lon entries are rad^2/s, so the 0.01 m^2 position density is
  // converted with 1/Re^2 (0.01 m^2/s = 2.46e-16 rad^2/s); altitude,
  // velocity, attitude and bias entries are already in state units.
  Eigen::VectorXd q_diag(15);
  const double m2_to_rad2 = 1.0 / (Utils::Re * Utils::Re);
  q_diag << 0.01 * m2_to_rad2, 0.01 * m2_to_rad2, 0.01, 0.5, 0.5, 0.1, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3;
  Q_ = q_diag.asDiagonal();
  tracker_->setQMatrix(Q_);

  // Initializing default R matrix. Units: the position states are
  // geodetic lat/lon in radians, so 2.0e-9 rad^2 is sigma ~285 m per
  // horizontal axis (NOT 5 m — the pre-fix comment claimed 5 m; see
  // fix-plan step 4 / defect 2 and doc/tuning.md, where 285 m is the
  // baseline R_pos the sweeps started from), 64 m^2 altitude.
  Eigen::VectorXd r_diag(6);
  r_diag << 2.0e-9, 2.0e-9,
      64.0, // position: lat(rad²) σ≈285m, lon(rad²) σ≈285m, alt(m²) σ=8m
      0.09, 0.09,
      0.25; // velocity: vN(m/s)² σ=0.3, vE(m/s)² σ=0.3, vD(m/s)² σ=0.5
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
                std::get<0>(ins_navigation_state_).transpose(), std::get<1>(ins_navigation_state_).transpose(),
                EKF_INS::Utils::toEulerAngles(std::get<2>(ins_navigation_state_)).transpose());
  // Set the most update state to provide
  {
    std::lock_guard<std::mutex> lock(state_mutex_);
    current_navigation_state_ = ins_navigation_state_;
    current_error_state_ = ins_error_state_;
    current_state_covariance_ = ins_error_state_covariance_;
  }
}

bool EKF::gateChiSquare3(const Eigen::Vector3d &z, const Eigen::Matrix3d &S, const char *label,
                         Eigen::LLT<Eigen::Matrix3d> &llt, double &d2) {
  // Fail-closed chi^2(3) gate at the per-instance chi_sq_3dof_ (default
  // CHI_SQ_3DOF = 12.84 = chi^2(3) at 99.50% CL — the single shared
  // threshold). A non-positive-definite S (diverged P) or a non-finite
  // statistic (NaN state/measurement) must never reach a correction —
  // `NaN > threshold` is false, so the finiteness check is
  // load-bearing. On success `llt` holds S's factorization for the gain
  // solve (no explicit inverse).
  // --- Finiteness BEFORE definiteness (the same contract as the joint
  // gate in updateWithGPSMeasurements): Eigen's LLT reports Success for
  // NaN/Inf input and an 1/inf solve backs out to 0, so a non-finite S
  // factorized first produced a FINITE, plausible d² and APPLIED the
  // correction (the fail-open this block closes — the 3-DOF path
  // reached it from updatePartialState: velocity/ZUPT updates and the
  // GPS dispatch marginals). Non-finite S/z → NonFinite in the gate
  // record; only a finite, still non-positive-definite S → the
  // pre-existing LLT-failure reject below (unchanged classification).
  if (!S.allFinite()) {
    last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
    logger_->warn("{} innovation rejected: non-finite innovation covariance S — update skipped", label);
    d2 = std::numeric_limits<double>::quiet_NaN();
    return false;
  }
  if (!z.allFinite()) {
    last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
    logger_->warn("{} innovation rejected: non-finite innovation z — update skipped", label);
    d2 = std::numeric_limits<double>::quiet_NaN();
    return false;
  }
  llt.compute(S);
  if (llt.info() != Eigen::Success) {
    logger_->warn("{} innovation rejected: S not positive definite (diverged covariance) — update skipped", label);
    d2 = std::numeric_limits<double>::quiet_NaN();
    return false;
  }
  d2 = z.transpose() * llt.solve(z);
  if (!std::isfinite(d2) || d2 > chi_sq_3dof_) {
    if (!std::isfinite(d2)) {
      // Defense in depth: S and z are finite above, so this only fires
      // on an overflowing solve — classified NonFinite, same as the
      // joint gate (an over-threshold d² records nothing here: the
      // caller's OverThreshold record must survive the marginal gate).
      last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
    }
    logger_->warn("{} innovation rejected: d²={:.1f} > threshold={:.1f} (or non-finite) — update skipped", label, d2,
                  chi_sq_3dof_);
    return false;
  }
  return true;
}

bool EKF::setChiSq6Dof(double chi2) {
  // Validated per-instance gate setter (remediation-plan step 2):
  // non-finite/non-positive values are rejected and the current
  // threshold kept — no global mutable config.
  if (!std::isfinite(chi2) || chi2 <= 0.0) {
    logger_->warn("setChiSq6Dof: rejected non-finite/non-positive threshold {} — keeping {:.2f}", chi2, chi_sq_6dof_);
    return false;
  }
  chi_sq_6dof_ = chi2;
  return true;
}

bool EKF::setChiSq3Dof(double chi2) {
  // Same validation contract as setChiSq6Dof (see above).
  if (!std::isfinite(chi2) || chi2 <= 0.0) {
    logger_->warn("setChiSq3Dof: rejected non-finite/non-positive threshold {} — keeping {:.2f}", chi2, chi_sq_3dof_);
    return false;
  }
  chi_sq_3dof_ = chi2;
  return true;
}

bool EKF::updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data) {
  // Thin delegate: the installed R_ is the effective measurement noise for
  // this call — passed by const reference into the shared body below, never
  // copied, never modified. Byte-identical to the historical behavior (the
  // body is the same code, reading R_ through the `R` parameter).
  return updateWithGPSMeasurementsImpl(std::move(gps_data), R_);
}

bool EKF::updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data,
                                    const Eigen::Matrix<double, 6, 1> &r_diag) {
  // Reset the joint-gate record FIRST (same contract as the legacy path —
  // a caller never reads a stale statistic/reason from a previous row).
  last_gps_coupled_chi2_ = std::numeric_limits<double>::quiet_NaN();
  last_gps_gate_fail_reason_ = GateFailReason::None;
  // Fail-closed validation of the EXPLICIT R, before anything else. An
  // invalid per-call R rejects the update — NEVER a silent fallback to the
  // installed R_ (a fallback would hide a bad per-call R behind a plausible
  // statistic and a correction computed from the wrong noise). The recorded
  // reason mirrors what the joint gate records for the same defect in S: a
  // non-finite R makes S non-finite (NonFinite), a non-positive diagonal
  // entry makes R itself non-positive-definite (NonPositiveDefinite).
  // state/P are untouched — no gate, dispatch or correction code has run.
  if (!r_diag.allFinite()) {
    last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
    last_gps_kind_ = GpsUpdateKind::Rejected;
    logger_->warn("GPS update rejected: non-finite explicit R — update skipped (no fallback to installed R)");
    return false;
  }
  if ((r_diag.array() <= 0.0).any()) {
    last_gps_gate_fail_reason_ = GateFailReason::NonPositiveDefinite;
    last_gps_kind_ = GpsUpdateKind::Rejected;
    logger_->warn("GPS update rejected: explicit R has a non-positive diagonal entry — update skipped "
                  "(no fallback to installed R)");
    return false;
  }
  // One diagonal matrix feeds the WHOLE update (coupled chi^2(6) gate,
  // both chi^2(3) marginals, dispatch decision, gain, both Joseph paths).
  // The installed R_ is not touched — the explicit value is used only
  // within this call and must not persist (reentrancy; a later legacy call
  // still uses R_).
  const Eigen::MatrixXd R = r_diag.asDiagonal();
  return updateWithGPSMeasurementsImpl(std::move(gps_data), R);
}

bool EKF::updateWithGPSMeasurementsImpl(std::vector<Eigen::Matrix<double, 6, 1>> gps_data, const Eigen::MatrixXd &R) {
  // Reset the joint-gate record FIRST so no caller can read a stale
  // statistic/reason from a previous row (remediation-plan step 2 —
  // every early return below leaves it at NaN/None).
  last_gps_coupled_chi2_ = std::numeric_limits<double>::quiet_NaN();
  last_gps_gate_fail_reason_ = GateFailReason::None;
  auto reject = [this](const char *reason) {
    last_gps_kind_ = GpsUpdateKind::Rejected;
    logger_->warn("GPS innovation rejected: {} — update skipped", reason);
    return false;
  };
  if (!is_running_) {
    logger_->warn("EKF::updateWithGPSMeasurements - EKF not running yet");
    last_gps_kind_ = GpsUpdateKind::Rejected;
    return false;
  }
  if (gps_data.empty()) {
    logger_->warn("EKF::updateWithGPSMeasurements - Got empty GPS data");
    last_gps_kind_ = GpsUpdateKind::Rejected;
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

  // Calculate Kalman gain
  Eigen::MatrixXd P = ins_error_state_covariance_;
  logger_->debug("EKF::updateWithGPSMeasurements - ins_error_state_covariance:\n{}", ins_error_state_covariance_);

  // --- Gate 1 (fix-plan step 4): the coupled chi^2(6) joint gate, unchanged
  // semantics — every row it admitted before step 4 is still admitted as a
  // JOINT correction (dispatch below only runs when this gate rejects, so
  // acceptance is a strict superset of the joint-only behavior). Fail-closed
  // as before: a non-positive-definite S (diverged P) rejects before ANY
  // correction — dispatch must not run on a P whose 6-DOF block is not
  // positive definite either (an indefinite S implies at least one suspect
  // block; the marginal gates below would then be gating on garbage).
  // `R` is the effective measurement noise of THIS call: the installed R_
  // (legacy overload) or the validated per-call diagonal (explicit-R
  // overload) — one value for the gate, the dispatch, the gain and the
  // Joseph update below.
  Eigen::MatrixXd S = H_ * P * H_.transpose() + R;
  // Coupled chi^2(6) threshold — the per-instance member (default
  // CHI_SQ_6DOF = 18.0 at 99.38% CL; setChiSq6Dof for sweeps).
  const double chi_sq_threshold_6dof = chi_sq_6dof_;
  // One factorization serves both the gate statistic and — on the joint
  // path below — the gain solve (no explicit S.inverse(), same as the
  // partial path in updatePartialState).
  // --- Finiteness BEFORE definiteness (remediation-plan step 2 review).
  // The gate used to factorize S first: every factorization failure was
  // classified NonPositiveDefinite and finiteness was only checked on the
  // resulting statistic — not enough, because Eigen's LLT reports Success
  // for NaN/Inf input and an 1/inf solve backs out to 0, so a non-finite
  // S can still produce a finite, plausible-looking d² (and a correction).
  // Explicit allFinite() checks on S and on the innovation z run BEFORE
  // the factorization: non-finite S/z → NonFinite; only a finite, still
  // non-positive-definite S → NonPositiveDefinite. Both still reject
  // fail-closed (state/P untouched) — only the recorded reason changes.
  if (!S.allFinite()) {
    last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
    return reject("non-finite innovation covariance S");
  }
  if (!z.allFinite()) {
    last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
    return reject("non-finite GPS innovation z");
  }
  Eigen::LLT<Eigen::MatrixXd> llt(S);
  {
    if (llt.info() != Eigen::Success) {
      last_gps_gate_fail_reason_ = GateFailReason::NonPositiveDefinite;
      return reject("S not positive definite (diverged covariance)");
    }
    double mahalanobis_sq = z.transpose() * llt.solve(z);
    if (!std::isfinite(mahalanobis_sq)) {
      // Defense in depth: S and z are finite above, so this only fires on
      // an overflowing solve. Record stays NaN (reset at the top) — no
      // meaningful statistic.
      last_gps_gate_fail_reason_ = GateFailReason::NonFinite;
      return reject("non-finite joint statistic");
    }
    last_gps_coupled_chi2_ = mahalanobis_sq;
    if (mahalanobis_sq > chi_sq_threshold_6dof) {
      last_gps_gate_fail_reason_ = GateFailReason::OverThreshold;
      logger_->warn("GPS innovation rejected: d²={:.1f} > threshold={:.1f} — "
                    "evaluating partial dispatch (fix-plan step 4)",
                    mahalanobis_sq, chi_sq_threshold_6dof);
      // --- Gate 2: the two fail-closed chi^2(3) marginals decide the
      // dispatch. Exactly one block good → apply that block's update
      // through updatePartialState (H selects the block, R is the block's
      // 3x3, chi^2(3) gate re-checked there against the refreshed state).
      // Both good → the coupled statistic is over the 6-DOF threshold
      // anyway (cross-block inconsistency the marginals cannot see) →
      // reject fail-closed, no partial application. Both bad → reject.
      Eigen::LLT<Eigen::Matrix3d> llt_pos, llt_vel;
      double d2_pos = 0.0, d2_vel = 0.0;
      const bool pos_pass = gateChiSquare3(z.head<3>(), P.topLeftCorner<3, 3>() + R.topLeftCorner<3, 3>(),
                                           "GPS position", llt_pos, d2_pos);
      const bool vel_pass =
          gateChiSquare3(z.tail<3>(), P.block<3, 3>(3, 3) + R.block<3, 3>(3, 3), "GPS velocity", llt_vel, d2_vel);
      if (pos_pass == vel_pass) {
        return reject(pos_pass ? "both marginals pass but the coupled statistic "
                                 "is over the chi^2(6) threshold (cross-block "
                                 "inconsistency)"
                               : "both marginal gates rejected the fix");
      }
      if (pos_pass) {
        // Position-only: the velocity block failed its gate, so the state
        // velocity (and with it the course the azimuth heuristic would
        // force-inject) is the suspect quantity — heading injection off.
        Eigen::Matrix<double, 3, 15> H_pos = Eigen::Matrix<double, 3, 15>::Zero();
        H_pos.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
        const bool applied =
            updatePartialState(H_pos, R.topLeftCorner<3, 3>(), Eigen::Vector3d(gps_data_mean.head<3>()),
                               /*allow_azimuth=*/false, "GPS position-only");
        last_gps_kind_ = applied ? GpsUpdateKind::PositionOnly : GpsUpdateKind::Rejected;
        return applied;
      }
      // Velocity-only: the velocity block just passed its gate, so the
      // state course is trustworthy — azimuth/course injection allowed
      // (same rule as a GPS velocity row in the joint path).
      Eigen::Matrix<double, 3, 15> H_vel = Eigen::Matrix<double, 3, 15>::Zero();
      H_vel.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
      const bool applied = updatePartialState(H_vel, R.block<3, 3>(3, 3), Eigen::Vector3d(gps_data_mean.tail<3>()),
                                              /*allow_azimuth=*/true, "GPS velocity-only");
      last_gps_kind_ = applied ? GpsUpdateKind::VelocityOnly : GpsUpdateKind::Rejected;
      return applied;
    }
  }
  last_gps_kind_ = GpsUpdateKind::Joint;
  // K = P·Hᵀ·S⁻¹ from the gate's factorization: (S⁻¹·H·P)ᵀ — identical
  // to P·Hᵀ·S⁻¹ for symmetric S/P, solved instead of inverted.
  Eigen::MatrixXd K = llt.solve(H_ * P).transpose();
  logger_->debug("EKF::updateWithGPSMeasurements - K:\n{}", K);

  // Azimuth alignment: force-inject the heading error as the difference
  // between the DCM-derived yaw and the course derived from the state's
  // horizontal velocity (course is indirectly GPS-corrected through the
  // velocity updates).
  bool inject_heading = false;
  if (is_vel_higher_than_threshold && use_azimuth_alignment_) {
    double course_heading = std::atan2(pos_vel_state(4), pos_vel_state(3));
    double ins_heading = Utils::yawFromDcm(std::get<2>(ins_navigation_state_));
    z_heading_ = std::remainder(ins_heading - course_heading, 2.0 * M_PI);
    logger_->debug("vel: {} course_heading: {} ins_heading: {} z_heading_: {}", vel, course_heading, ins_heading,
                   z_heading_);

    // Ambiguity guard: if course and heading disagree by more than ~90°,
    // the difference is almost certainly a 180° flip (Euler branch noise
    // or a genuinely wrong course), not a legitimate correction — do not
    // inject, keep the Kalman-corrected yaw error instead.
    if (std::abs(z_heading_) > M_PI / 2.0) {
      logger_->warn("Azimuth alignment blocked: heading/course disagree by {:.1f}° "
                    "(ins: {:.1f}°, course: {:.1f}°) — no heading injection",
                    std::abs(z_heading_) * 180.0 / M_PI, ins_heading * 180.0 / M_PI, course_heading * 180.0 / M_PI);
      inject_heading = false;
    } else {
      inject_heading = true;
    }
  }
  logger_->debug("EKF::updateWithGPSMeasurements - z: {}", z.transpose());

  // Correction step — JOSEPH form (fix-plan step 4, applied uniformly to
  // every update path: joint, position-only, velocity-only, ZUPT):
  //   P⁺ = (I − K·H)·P·(I − K·H)ᵀ + K·R·Kᵀ
  // which is algebraically (I − K·H)·P for the exact gain K = P·Hᵀ·S⁻¹
  // but stays symmetric positive semi-definite under the rounded LLT
  // solve, unlike the bare (I − K·H)·P. Explicit symmetrization removes
  // the last asymmetric rounding.
  fixed_error_state_ = ins_error_state_ + K * (z - H_ * ins_error_state_);
  logger_->debug("EKF::updateWithGPSMeasurements - fixed_error_state: {}", fixed_error_state_.transpose());
  {
    const Eigen::Matrix<double, 15, 15> i_kh = Eigen::Matrix<double, 15, 15>::Identity() - K * H_;
    Eigen::Matrix<double, 15, 15> p_new = i_kh * P * i_kh.transpose() + K * R * K.transpose();
    fixed_error_state_covariance_ = 0.5 * (p_new + p_new.transpose()).eval();
  }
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
  tracker_->navigation_state_ptr_->setState(std::get<0>(fixed_navigation_state_), std::get<1>(fixed_navigation_state_),
                                            std::get<2>(fixed_navigation_state_));
  tracker_->error_state_covariance_ptr_->setPMatrix(fixed_error_state_covariance_);
  logger_->info("updateWithGPSMeasurements - p_n: {} v_n: {} T_n: {}", std::get<0>(fixed_navigation_state_).transpose(),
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
  return true; // joint correction applied (coupled gate passed)
}

bool EKF::updatePartialState(const Eigen::MatrixXd &H, const Eigen::Matrix3d &R_block,
                             const Eigen::VectorXd &measurement, bool allow_azimuth, const char *label) {
  if (!is_running_) {
    logger_->warn("EKF::updatePartialState - EKF not running yet");
    return false;
  }
  // Entry refresh (idempotent — the same reads when no correction
  // happened since the last propagation): the velocity path may run
  // back-to-back with another correction on the same row, and must
  // always compute against the tracker's current state/P (back-to-back
  // corrections, defect 3).
  ins_navigation_state_ = tracker_->getNavigationState();
  ins_error_state_ = tracker_->getErrorState();
  ins_error_state_covariance_ = tracker_->getErrorStateCovariance();

  // z = H·(nominal [p; v; 0…0]) − measurement: H selects the measured
  // block (δv for the velocity update), so the innovation and the gain
  // never involve the unmeasured states directly — only through the
  // cross-covariance injection.
  Eigen::VectorXd pos_vel_state(6);
  pos_vel_state << std::get<0>(ins_navigation_state_), std::get<1>(ins_navigation_state_);
  Eigen::VectorXd x15 = Eigen::VectorXd::Zero(15);
  x15.head<6>() = pos_vel_state;
  Eigen::VectorXd z = H * x15 - measurement;
  logger_->debug("{} - z: {}", label, z.transpose());

  Eigen::MatrixXd P = ins_error_state_covariance_;
  Eigen::Matrix3d S = H * P * H.transpose() + R_block;

  // Fail-closed chi^2(3) gate at the per-instance chi_sq_3dof_ (default
  // CHI_SQ_3DOF); `llt` is reused for the
  // gain — solved, never inverted.
  Eigen::LLT<Eigen::Matrix3d> llt;
  double d2 = 0.0;
  if (!gateChiSquare3(z, S, label, llt, d2)) {
    return false;
  }
  Eigen::MatrixXd K = llt.solve(H * P).transpose();

  // Azimuth/course force-injection (the pre-existing heuristic): only
  // when the caller allows it — GPS velocity rows do (course from a real
  // fix), ZUPT never does (a zero-velocity measurement carries no course)
  // — and the state's horizontal speed clears velocity_threshold_.
  bool inject_heading = false;
  if (allow_azimuth && use_azimuth_alignment_) {
    const Eigen::Vector3d v_state = std::get<1>(ins_navigation_state_);
    const double vel = std::sqrt(v_state(0) * v_state(0) + v_state(1) * v_state(1));
    if (vel >= velocity_threshold_) {
      double course_heading = std::atan2(v_state(1), v_state(0));
      double ins_heading = Utils::yawFromDcm(std::get<2>(ins_navigation_state_));
      z_heading_ = std::remainder(ins_heading - course_heading, 2.0 * M_PI);
      logger_->debug("vel: {} course_heading: {} ins_heading: {} z_heading_: {}", vel, course_heading, ins_heading,
                     z_heading_);
      if (std::abs(z_heading_) > M_PI / 2.0) {
        logger_->warn("Azimuth alignment blocked: heading/course disagree by {:.1f}° "
                      "(ins: {:.1f}°, course: {:.1f}°) — no heading injection",
                      std::abs(z_heading_) * 180.0 / M_PI, ins_heading * 180.0 / M_PI, course_heading * 180.0 / M_PI);
        inject_heading = false;
      } else {
        inject_heading = true;
      }
    }
  }

  // Correction step — same structure as the joint GPS update: the full
  // error-state correction (cross-covariance spreads the block's
  // information into the unmeasured states), JOSEPH-form covariance
  // update consistent with THIS H and THIS block's R:
  //   P⁺ = (I − K·H)·P·(I − K·H)ᵀ + K·R_block·Kᵀ  (+ symmetrization)
  // — fix-plan step 4 applies Joseph uniformly across joint,
  // position-only, velocity-only and ZUPT updates (this function is the
  // shared core of all four partial paths).
  fixed_error_state_ = ins_error_state_ + K * (z - H * ins_error_state_);
  {
    const Eigen::MatrixXd i_kh = Eigen::MatrixXd::Identity(15, 15) - K * H;
    Eigen::MatrixXd p_new = i_kh * P * i_kh.transpose() + K * R_block * K.transpose();
    fixed_error_state_covariance_ = 0.5 * (p_new + p_new.transpose()).eval();
  }
  // Position correction (cross-covariance only when H selects δv)
  std::get<0>(fixed_navigation_state_) = std::get<0>(ins_navigation_state_) - fixed_error_state_.segment<3>(0);
  // Velocity correction (cross-covariance only when H selects δp)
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

  // Reset step
  tracker_->error_state_ptr_->resetErrorState();
  tracker_->navigation_state_ptr_->setState(std::get<0>(fixed_navigation_state_), std::get<1>(fixed_navigation_state_),
                                            std::get<2>(fixed_navigation_state_));
  tracker_->error_state_covariance_ptr_->setPMatrix(fixed_error_state_covariance_);
  logger_->info("{} - p_n: {} v_n: {} T_n: {}", label, std::get<0>(fixed_navigation_state_).transpose(),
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
  return true; // correction applied — the 3-DOF gate passed
}

bool EKF::updateWithVelocityMeasurement(Eigen::Vector3d velocity, const Eigen::Matrix3d &R_velocity,
                                        bool allow_heading_injection) {
  // Generic NED-velocity measurement update: H selects ONLY the velocity
  // error states (rows 3..5), R is the per-call velocity-only 3x3
  // covariance, gate at the per-instance chi_sq_3dof_ (default
  // CHI_SQ_3DOF). Used by the thin ZUPT wrapper
  // below AND by the GPS velocity-only dispatch branch of
  // updateWithGPSMeasurements (fix-plan step 4 — both directions of the
  // partial GPS dispatch live there).
  Eigen::Matrix<double, 3, 15> H = Eigen::Matrix<double, 3, 15>::Zero();
  H.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
  return updatePartialState(H, R_velocity, velocity, allow_heading_injection, "Velocity measurement");
}

bool EKF::updateWithZuptVelocity(Eigen::Vector3d velocity, const Eigen::Matrix3d &R_velocity) {
  // Thin ZUPT wrapper over the generic NED-velocity update: the
  // zero-velocity measurement semantics live in the caller, and
  // heading/course injection is disabled — a ZUPT carries no course
  // information (the velocity_threshold_ guard would also block it at a
  // stop; the explicit flag keeps that guaranteed).
  return updateWithVelocityMeasurement(velocity, R_velocity, false);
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

void EKF::setInitialCovariance(const Eigen::MatrixXd &P0) { tracker_->error_state_covariance_ptr_->setPMatrix(P0); }

bool EKF::setLatitudeAwareInitialCovariance(double phi0) {
  // Thin forward to the covariance component (which owns the default-P₀
  // math and the fail-closed φ0 validation); log the rejection here where
  // the logger lives. Purely opt-in — never called ⇒ byte-identical
  // default behavior.
  if (!tracker_->error_state_covariance_ptr_->setLatitudeAwareInitialCovariance(phi0)) {
    logger_->warn("setLatitudeAwareInitialCovariance: rejected invalid reference latitude {} (non-finite or "
                  "|phi0| > pi/2) — P0 unchanged",
                  phi0);
    return false;
  }
  return true;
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

void EKF::start() { is_running_ = true; }
} // namespace EKF_INS