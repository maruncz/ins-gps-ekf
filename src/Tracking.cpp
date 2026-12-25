//
// Created by Or Salmon on 18/05/18.
//

#include "Tracking.h"

namespace EKF_INS {
Tracking::Tracking(bool use_azimuth_alignment) : use_azimuth_alignment_(use_azimuth_alignment) {
  try {
    logger_ = spdlog::get("ekf_ins_logger");
  }
  catch (const spdlog::spdlog_ex &ex) {
    std::cout << "Log initialization failed: " << ex.what() << std::endl;
  }
  navigation_state_ptr_.reset(new EKF_INS::NavigationState());
  error_state_ptr_.reset(new EKF_INS::ErrorState(navigation_state_ptr_,use_azimuth_alignment_));
  error_state_covariance_ptr_.reset(new EKF_INS::ErrorStateCovariance(error_state_ptr_));
}

void Tracking::updateTrackingWithAccelerometer(Eigen::Vector3d f_bi_b) {
  f_measurements_.push_back(f_bi_b);
  checkAndUpdate();
}

void Tracking::updateTrackingWithGyro(Eigen::Vector3d omega_bi_b) {
  g_measurements_.push_back(omega_bi_b);
  checkAndUpdate();
}

void Tracking::updateTrackingWithMeasurements(Eigen::Vector3d f_bi_b,
                                              Eigen::Vector3d omega_bi_b) {
  navigation_state_ptr_->updateStateWithMeasurements(f_bi_b, omega_bi_b);
  navigation_state_ptr_->integrateState(dt_);
  error_state_ptr_->updateStateWithMeasurements(f_bi_b, omega_bi_b);
  error_state_ptr_->integrateState(dt_);
  double cov_dt = (covariance_dt_ > 0.0) ? covariance_dt_ : dt_;
  error_state_covariance_ptr_->updateCovarianceMatrix(cov_dt);
}

void Tracking::setNavigationInitialState(const Eigen::Vector3d p,
                                         const Eigen::Vector3d v,
                                         const Eigen::Matrix3d T) {
  navigation_state_ptr_->setState(p, v, T);
}

void Tracking::checkAndUpdate() {
  if (!f_measurements_.empty() && !g_measurements_.empty()) {
    Eigen::Vector3d f_mean = Utils::calcMeanVector(f_measurements_);
    Eigen::Vector3d g_mean = Utils::calcMeanVector(g_measurements_);
    f_measurements_.clear();
    g_measurements_.clear();
    // Timestamps must be provided explicitly via setForcedDt(). The wall-clock
    // fallback was removed on purpose: without a forced dt the update is
    // skipped with an error rather than silently integrated on the wrong
    // time base (the old fallback seeded chaotic, run-to-run divergence).
    if (forced_dt_ <= 0.0) {
      if (logger_) logger_->error(
          "No forced dt set — IMU update skipped. Provide the sensor dt "
          "(seconds) via EKF::setForcedDt() before IMU updates.");
      return;
    }
    dt_ = forced_dt_;
    updateTrackingWithMeasurements(f_mean, g_mean);
  }
}

void Tracking::setForcedDt(double dt_s) { forced_dt_ = dt_s; }

void Tracking::setCovarianceDt(double dt_s) { covariance_dt_ = dt_s; }

void Tracking::setQMatrix(const Eigen::MatrixXd &Q) {
  error_state_covariance_ptr_->setQMatrix(Q);
}
} // namespace EKF_INS
