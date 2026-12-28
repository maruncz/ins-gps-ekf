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

// Shared chi-square threshold for every 3-DOF innovation gate: the
// (ZUPT) velocity update and the app-side per-block NIS diagnostics
// (imudp::detail::GATE_CHI2_3DOF aliases this — one named literal across
// the two repositories, fix-plan step 3). The joint GPS gate uses its
// own chi^2(6) threshold (18.0) inside updateWithGPSMeasurements.
// 12.84 = chi^2(3) at 99.50% CL.
inline constexpr double CHI_SQ_3DOF = 12.84;

class EKF {
 public:
  EKF();
  void updateWithInertialMeasurement(Eigen::Vector3d data, enum Type type);
  // GPS correction — joint-only semantics (fix-plan step 3 kept only the
  // no-regret parts): the coupled chi^2(6) gate at 18.0 (χ²(6) at
  // 99.38% CL) decides on the full 6-DOF innovation, now FAIL-CLOSED —
  // a non-positive-definite S (diverged P) or a non-finite statistic
  // rejects before any correction runs (state/P untouched), matching
  // gateChiSquare3's convention. The step-1 entry refresh of state/P is
  // retained. Partial GPS dispatch (both directions: position-only when
  // a velocity rejection would otherwise veto the fix; velocity-only
  // when position fails) is DEFERRED to fix-plan step 4 together with
  // the defect-2 covariance-units fix — measured at step 3, partial
  // updates in either direction are unsafe at the current corrupt P
  // units (velocity-only drags position through the p-v cross-
  // covariance; position-only drags velocity). Returns true iff the
  // joint correction was applied (= exported gps_accepted).
  bool updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data);
  // Generic NED-velocity measurement update (3-DOF): measurement =
  // `velocity`, H selects ONLY the velocity error states, per-call
  // velocity-only 3x3 R, chi-square gate at CHI_SQ_3DOF (fail-closed on
  // non-positive-definite S / non-finite statistic), cross-covariance
  // position/attitude injection. Used by the thin ZUPT wrapper below
  // (ZUPT keeps its own velocity-only measurement: a different,
  // confirmed-stop-authorized measurement source — not GPS cross-
  // correlation — so its cross-covariance injection is unaffected by the
  // GPS partial-dispatch deferral). `allow_heading_injection` gates the
  // azimuth force-injection heuristic (course is only meaningful when
  // the velocity came from a real GPS fix; the ZUPT wrapper passes
  // false). Returns true iff the correction was applied.
  bool updateWithVelocityMeasurement(Eigen::Vector3d velocity, const Eigen::Matrix3d &R_velocity,
                                     bool allow_heading_injection = true);
  // Thin ZUPT wrapper: zero-velocity measurement, heading injection off.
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
  // Fail-closed chi^2(3) gate used by the velocity update: computes the
  // LLT of S into `llt` (reused by the gain solve on success) and d² into
  // `d2`; returns false — with state/P untouched — when S is not positive
  // definite, d² is non-finite, or d² > CHI_SQ_3DOF (each rejection
  // logged with `label`). The joint GPS gate follows the same convention
  // (its own chi^2(6) threshold).
  bool gateChiSquare3(const Eigen::Vector3d &z, const Eigen::Matrix3d &S, const char *label,
                      Eigen::LLT<Eigen::Matrix3d> &llt, double &d2);

  // Core of the velocity measurement update: idempotent entry refresh,
  // z = H·nominal − measurement, fail-closed chi^2(3) gate, gain from
  // the gate's LLT, correction with covariance update consistent with H
  // ((I − K·H)·P). `allow_azimuth` gates the course/heading force-
  // injection heuristic (GPS-sourced velocities: yes; ZUPT: no).
  bool updatePartialState(const Eigen::MatrixXd &H, const Eigen::Matrix3d &R_block, const Eigen::VectorXd &measurement,
                          bool allow_azimuth, const char *label);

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
