//
// Created by Or Salmon on 22/06/18.
//

#ifndef EKF_INS_EKF_H
#define EKF_INS_EKF_H

#include "Core.h"
#include "Tracking.h"
#include <mutex>

namespace EKF_INS {
enum Type { ACCELEROMETER, GYRO };
class EKF {
 public:
  EKF();
  void updateWithInertialMeasurement(Eigen::Vector3d data, enum Type type);
  bool updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data);
  // Dedicated 3-DOF zero-velocity update (ZUPT): measurement = `velocity`
  // (zero NED at a stop), H selects ONLY the velocity error states, R is the
  // velocity-only 3x3 covariance, chi-square gate at 3 DOF (12.84 =
  // chi^2(3) at 99.50% CL, matching the app's per-block GATE_CHI2_3DOF).
  // The 6-DOF GPS gate and the position block are not involved. Fails
  // closed (returns false, state/P untouched) on a non-positive-definite
  // innovation covariance or a non-finite statistic. Returns true iff the
  // correction was applied.
  bool updateWithZuptVelocity(Eigen::Vector3d velocity, const Eigen::Matrix3d &R_velocity);
  Eigen::VectorXd getErrorState();
  std::tuple<Eigen::Vector3d, Eigen::Vector3d, Eigen::Matrix3d> getNavigationState();
  Eigen::MatrixXd getErrorStateCovariance();
  Eigen::Vector3d getPositionState();
  Eigen::Vector3d getVelocityState();
  Eigen::Matrix3d getOrientationState();
  double getAzimuth();
  void setQMatrix(const Eigen::MatrixXd &Q);
  void setRMatrix(const Eigen::MatrixXd &R);
  void setInitialCovariance(const Eigen::MatrixXd &P0);
  void setForcedDt(double dt_s);
  void setCovarianceDt(double dt_s);
  void setVelocityThreshold(double v) { velocity_threshold_ = v; }
  void setInitialState(Eigen::Vector3d p_0, Eigen::Vector3d v_0, Eigen::Matrix3d T_0);
  void start();

 private:
  std::unique_ptr<Tracking> tracker_;

  Eigen::VectorXd fixed_error_state_, ins_error_state_, current_error_state_;
  Eigen::MatrixXd fixed_error_state_covariance_, ins_error_state_covariance_, current_state_covariance_;
  std::tuple<Eigen::Vector3d, Eigen::Vector3d, Eigen::Matrix3d> ins_navigation_state_, fixed_navigation_state_, current_navigation_state_;
  double azimuth_;

  Eigen::MatrixXd Q_;
  Eigen::MatrixXd R_;
  Eigen::MatrixXd H_;

  bool is_running_;

  std::unique_ptr<spdlog::logger> logger_;
  std::shared_ptr<spdlog::sinks::stdout_color_sink_mt> console_sink_;
  std::shared_ptr<spdlog::sinks::rotating_file_sink_mt> file_sink_;

  std::mutex state_mutex_;

  double velocity_threshold_ = 5.0;
  double z_heading_;
  const bool use_azimuth_alignment_;
};
} // namespace EKF_INS

#endif // EKF_INS_EKF_H
