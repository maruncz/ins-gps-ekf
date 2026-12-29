//
// Created by Or Salmon on 20/06/18.
//

#include "ErrorStateCovariance.h"
#include <cmath>

namespace EKF_INS {
ErrorStateCovariance::ErrorStateCovariance(std::shared_ptr<EKF_INS::ErrorState> error_state_ptr)
    : P_(15, 15), Q_(15, 15) {
  error_state_ptr_ = error_state_ptr;
  // Initialize P with reasonable default uncertainties
  // Position: (5m)^2 for horizontal, (10m)^2 for altitude
  // Velocity: (0.5 m/s)^2 for each axis
  // Attitude: (3 deg)^2 for roll/pitch, (10 deg)^2 for yaw (for land vehicles)
  // Accel bias: (0.1 m/s^2)^2
  // Gyro bias: (0.01 rad/s)^2 = (0.57 deg/s)^2
  //
  // UNITS (fix-plan step 4, defect 2): the horizontal position error
  // states are geodetic lat/lon in RADIANS, so the (5 m)^2 horizontal
  // variance is converted to rad^2 here — the pre-fix code stored the raw
  // 25 (metres squared) into rad^2 states, i.e. an ~1e15 m^2 prior that
  // made P >> R_pos from initialization (position gain pinned at ~1, R_pos
  // inert, and the inflated lat/lon variance leaking into the p-v
  // cross-covariance). Altitude (m^2) and every other block are already in
  // state units and stay as they are.
  //
  // SPHERICAL APPROXIMATION (documented deliberately): both horizontal
  // entries scale by 1/Re^2 with no latitude factor — at 49 deg the
  // claimed 5 m prior is 4.99 m north but ~3.28 m east (1 rad of
  // longitude spans Re*cos(phi)). This constructor runs BEFORE
  // setInitialState knows the latitude, so a latitude-aware conversion
  // would have to move into the start path and stay consistent with the
  // consuming repo's R_pos — documented instead (doc/tuning.md,
  // "Longitude approximation").
  //
  // Zero FIRST: Eigen MatrixXd allocation is uninitialized garbage, and only
  // the diagonal is set below. Uninitialized off-diagonals made P_pred (and
  // every downstream gate decision) nondeterministic.
  P_.setZero();
  const double m2_to_rad2 = 1.0 / (Utils::Re * Utils::Re); // (5 m)^2 = 6.15e-13 rad^2
  // Same arithmetic as always (defaultP0Diag holds the verbatim expressions):
  // with no opt-in call the P₀ installed here is byte-identical to the
  // historical spherical default.
  P_.diagonal() = defaultP0Diag(m2_to_rad2, m2_to_rad2);
  Q_.setZero();
}

ErrorStateCovariance::ErrorStateCovariance(std::shared_ptr<EKF_INS::ErrorState> error_state_ptr,
                                           const Eigen::MatrixXd &Q)
    : ErrorStateCovariance(error_state_ptr) {
  setQMatrix(Q);
}

Eigen::Matrix<double, 15, 1> ErrorStateCovariance::defaultP0Diag(double north_m2_to_unit2, double east_m2_to_unit2) {
  // Default P₀ diagonal — the expressions are the historical ones, verbatim
  // (see the constructor's unit/spherical comments): only entries 0 and 1
  // are unit conversions of the (5 m)² horizontal prior, everything else is
  // already in error-state units.
  Eigen::Matrix<double, 15, 1> diag;
  diag << std::pow(5.0, 2) * north_m2_to_unit2, std::pow(5.0, 2) * east_m2_to_unit2, std::pow(10.0, 2),
      std::pow(0.5, 2), std::pow(0.5, 2), std::pow(0.5, 2), std::pow(3.0 * M_PI / 180.0, 2),
      std::pow(3.0 * M_PI / 180.0, 2), std::pow(10.0 * M_PI / 180.0, 2), std::pow(0.1, 2), std::pow(0.1, 2),
      std::pow(0.1, 2), std::pow(0.01, 2), std::pow(0.01, 2), std::pow(0.01, 2);
  return diag;
}

bool ErrorStateCovariance::setLatitudeAwareInitialCovariance(double phi0) {
  // Opt-in, fixed-φ0 policy: ONE reference latitude at init time. The
  // conversion is exact geodesy — 1 rad of latitude spans Rm(φ0) metres,
  // 1 rad of longitude spans Rn(φ0)·cos(φ0) metres — so reading the
  // installed prior back in metres gives exactly (5 m) on both axes at
  // φ0 (the spherical default claims ~3.28 m east at 49°).
  // Fail-closed: non-finite or out-of-range latitude → false, P untouched
  // (never a silent fall back to the spherical default).
  if (!std::isfinite(phi0) || std::abs(phi0) > M_PI / 2.0) {
    return false;
  }
  const double rm = Utils::Rm(phi0);
  const double east_m_per_rad = Utils::Rn(phi0) * std::cos(phi0);
  P_ = defaultP0Diag(1.0 / (rm * rm), 1.0 / (east_m_per_rad * east_m_per_rad)).asDiagonal();
  return true;
}

void ErrorStateCovariance::setQMatrix(const Eigen::MatrixXd &Q) { Q_ = Q; }

void ErrorStateCovariance::updateCovarianceMatrix(double dt) {
  Eigen::MatrixXd phi = error_state_ptr_->getTransitionMatrix(dt);
  // Process noise discretization (first-order Euler approximation):
  //   Q_d ≈ Q_c * dt
  // where Q_c is the CONTINUOUS-TIME process noise spectral density (15x15
  // diagonal set via setQMatrix / setCovarianceDt), stated in ERROR-STATE UNITS
  // — rad^2/s for the geodetic lat/lon position states and the attitude states,
  // m^2/s for altitude, (m/s)^2/s for velocity, etc. (fix-plan step 4, defect
  // 2: a Q_DP documented in metres used to be added as rad^2/s to the lat/lon
  // states). The full G*Q_c*G^T projection through the noise input matrix G is
  // deferred to future work — for now G = I (noise applied directly to error
  // states).
  //
  // The covariance dt can be independently set via setCovarianceDt(). When set,
  // it overrides the IMU propagation dt for covariance prediction only.
  P_ = phi * P_ * phi.transpose() + Q_ * dt;
}

Eigen::MatrixXd ErrorStateCovariance::getErrorStateCovariance() { return P_; }

void ErrorStateCovariance::setPMatrix(const Eigen::MatrixXd &P) { P_ = P; }
} // namespace EKF_INS
