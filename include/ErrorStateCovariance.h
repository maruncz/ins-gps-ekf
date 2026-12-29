//
// Created by Or Salmon on 20/06/18.
//

#ifndef EKF_INS_ERRORSTATECOVARIANCE_H
#define EKF_INS_ERRORSTATECOVARIANCE_H

#include "Core.h"
#include "ErrorState.h"

namespace EKF_INS {
class ErrorStateCovariance {
 public:
  ErrorStateCovariance(std::shared_ptr<EKF_INS::ErrorState> error_state_ptr);
  ErrorStateCovariance(std::shared_ptr<EKF_INS::ErrorState> error_state_ptr, const Eigen::MatrixXd &Q);
  void setQMatrix(const Eigen::MatrixXd &Q);
  void updateCovarianceMatrix(double dt);
  Eigen::MatrixXd getErrorStateCovariance();
  void setPMatrix(const Eigen::MatrixXd &P);
  // Opt-in latitude-aware conversion of the DEFAULT initial covariance P₀
  // (fixed-φ0 policy: the conversion uses ONE reference latitude supplied
  // here at init time — never per-row). Reinstalls the constructor's
  // default P₀ with the horizontal (5 m)² prior converted exactly:
  //   north (latitude):  (5 m)² / Rm(φ0)²          — metres per radian of
  //                                                   latitude
  //   east  (longitude): (5 m)² / (Rn(φ0)·cos φ0)² — metres per radian of
  //                                                   longitude (prime-
  //                                                   vertical radius ×
  //                                                   cos φ0)
  // every other entry (altitude, velocity, attitude, biases) is the same
  // state-unit constant as the constructor's default. Reading the result
  // back in metres gives exactly 5 m north and 5 m east at φ0 (the
  // spherical constructor default converts both axes with 1/Re² and
  // therefore claims ~3.28 m east at 49° — see the constructor comment).
  // Returns false — P untouched — for a non-finite φ0 or |φ0| > π/2
  // (fail-closed, same convention as the gate setters). Calling this is
  // purely opt-in: with it never called, P₀ is byte-identical to the
  // historical spherical default.
  bool setLatitudeAwareInitialCovariance(double phi0);

 private:
  // Builds the default P₀ diagonal. The horizontal position variances
  // (entries 0, 1) are (5 m)² multiplied by the caller-supplied
  // metres²→state-unit conversion factors (the constructor passes
  // 1/Re² for both axes — the historical spherical default; the
  // latitude-aware opt-in passes 1/Rm(φ0)² and 1/(Rn(φ0)·cos φ0)²);
  // all other entries are fixed state-unit constants. Shared so the
  // default and the opt-in can never drift apart.
  static Eigen::Matrix<double, 15, 1> defaultP0Diag(double north_m2_to_unit2, double east_m2_to_unit2);

  Eigen::MatrixXd Q_;
  Eigen::MatrixXd P_;

  std::shared_ptr<EKF_INS::ErrorState> error_state_ptr_;
};
} // namespace EKF_INS

#endif // EKF_INS_ERRORSTATECOVARIANCE_H
