//
// Created by Or Salmon on 22/06/18.
//

#ifndef EKF_INS_EKF_H
#define EKF_INS_EKF_H

#include "Core.h"
#include "Tracking.h"
#include <limits>
#include <mutex>

namespace EKF_INS {
enum Type { ACCELEROMETER, GYRO };

// Outcome of the last EKF::updateWithGPSMeasurements call — the branch
// the GPS gate took (fix-plan step 4). Exported by the app's --diag
// sidecar (gps_update_kind column) so acceptance counts per branch are
// unambiguous; gps_attempted/gps_accepted stay GPS-only as before.
//   Rejected      — no correction applied (state/P untouched)
//   Joint         — the coupled chi^2(6) = 18.0 gate passed, full 6-DOF
//                   correction
//   PositionOnly  — joint gate rejected, velocity marginal failed its
//                   chi^2(3) gate but the position marginal passed →
//                   position-only fallback update
//   VelocityOnly  — joint gate rejected, position marginal failed but
//                   the velocity marginal passed → velocity-only
//                   fallback update
enum class GpsUpdateKind { Rejected, Joint, PositionOnly, VelocityOnly };

// Stable lowercase name of a kind for diagnostics export.
inline constexpr const char *gpsUpdateKindName(GpsUpdateKind kind) {
  switch (kind) {
  case GpsUpdateKind::Joint:
    return "joint";
  case GpsUpdateKind::PositionOnly:
    return "position_only";
  case GpsUpdateKind::VelocityOnly:
    return "velocity_only";
  default:
    return "rejected";
  }
}

// Shared chi-square threshold for every 3-DOF innovation gate: the
// (ZUPT) velocity update and the app-side per-block NIS diagnostics
// (imudp::detail::GATE_CHI2_3DOF aliases this — one named literal across
// the two repositories, fix-plan step 3). The joint GPS gate uses its
// own chi^2(6) threshold (CHI_SQ_6DOF below).
// 12.84 = chi^2(3) at 99.50% CL.
// These are the HISTORICAL DEFAULTS: each EKF instance keeps its own
// overridable copy (setChiSq6Dof/setChiSq3Dof — validated, per-instance,
// no global mutable config; remediation-plan step 2), so the named
// literals stay the single source of the default values while a sweep
// can retune one filter without touching the other.
inline constexpr double CHI_SQ_3DOF = 12.84;
// chi^2(6) at 99.38% CL — the coupled GPS joint-gate default (was a
// function-local constant inside updateWithGPSMeasurements).
inline constexpr double CHI_SQ_6DOF = 18.0;

// Why the coupled chi^2(6) joint gate of the most recent
// updateWithGPSMeasurements call rejected (remediation-plan step 2 —
// exported by the app's --diag sidecar, gate_fail_reason column).
//   None                 — the gate did not fail (it passed, or no GPS
//                          update has run on this instance yet)
//   NonPositiveDefinite  — S failed its LLT (diverged covariance);
//                          fail-closed, state/P untouched
//   NonFinite            — the statistic is non-finite (NaN state or
//                          measurement); fail-closed
//   OverThreshold        — finite d² above the chi^2(6) threshold; the
//                          marginal dispatch then decides the branch
enum class GateFailReason { None, NonPositiveDefinite, NonFinite, OverThreshold };

// Stable lowercase name of a reason for diagnostics export ("" for None).
inline constexpr const char *gateFailReasonName(GateFailReason reason) {
  switch (reason) {
  case GateFailReason::NonPositiveDefinite:
    return "non_pd";
  case GateFailReason::NonFinite:
    return "non_finite";
  case GateFailReason::OverThreshold:
    return "over_threshold";
  default:
    return "";
  }
}

class EKF {
 public:
  EKF();
  void updateWithInertialMeasurement(Eigen::Vector3d data, enum Type type);
  // GPS correction — joint-first semantics with partial dispatch as the
  // fallback (fix-plan step 4):
  //   1. the coupled chi^2(6) = 18.0 gate (chi^2(6) at 99.38% CL) on the
  //      full innovation, FAIL-CLOSED — a non-positive-definite S
  //      (diverged P) rejects before any correction runs (state/P
  //      untouched), matching gateChiSquare3's convention; a passing
  //      joint gate applies the joint 6-DOF correction (kind = Joint).
  //      Every row the joint gate admitted is still a joint correction —
  //      dispatch only ever ADDS accepted rows (acceptance is a strict
  //      superset of the joint-only behavior).
  //   2. when the joint gate rejects on its STATISTIC, the two fail-closed
  //      chi^2(3) = CHI_SQ_3DOF marginals decide the dispatch:
  //      position marginal passes / velocity fails → position-only
  //      update (kind = PositionOnly), velocity passes / position fails →
  //      velocity-only update (kind = VelocityOnly), both fail → reject.
  //      Both marginals passing while the coupled statistic is still over
  //      the 6-DOF threshold is a cross-block inconsistency the marginals
  //      cannot see → reject fail-closed (no partial application).
  //   The step-1 entry refresh of state/P is retained. Partial updates go
  //   through updatePartialState (H selects the measured block, R is that
  //   block's 3x3, chi^2(3) gate, cross-covariance injection into the
  //   unmeasured states). The position-only branch does NOT run the
  //   azimuth/course force-injection heuristic (it fires precisely when
  //   the velocity innovation failed — the state course is the suspect
  //   quantity); the velocity-only branch does (its velocity just passed
  //   its gate, so the course is trustworthy). Returns true iff ANY
  //   correction was applied (= exported gps_accepted); the branch is
  //   reported by lastGpsUpdateKind().
  bool updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data);
  // Explicit-R overload of the GPS update (REQUIRED second argument — no
  // default, so the overloads can never be confused at a call site).
  // Identical joint-gate / marginal-dispatch / gain / Joseph semantics to
  // the legacy overload above, except that the EFFECTIVE measurement noise
  // for THIS call is `r_diag` instead of the installed R_:
  //   - ONE value feeds the whole update — the coupled chi^2(6) gate, both
  //     chi^2(3) marginals, the dispatch decision, the Kalman gain and both
  //     Joseph covariance paths (no per-branch R);
  //   - the installed R_ member is NEVER written (reentrancy; the explicit
  //     value must not persist) — a later legacy call still uses R_,
  //     bit-identically to a run that never saw an explicit-R call;
  //   - `r_diag` is the DIAGONAL of the 6x6 measurement noise in the same
  //     units as setRMatrix's diagonal — [lat (rad²), lon (rad²), alt
  //     (m²), vN ((m/s)²), vE, vD] — converted to a full diagonal matrix
  //     internally. A diagonal is sufficient for the dynamic-lag inflation
  //     model (diagonal ΔR, PSD by construction) and keeps PSD-unsafe dense
  //     inputs out of this path; a dense R remains installable once via
  //     setRMatrix for the legacy overload.
  //   FAIL-CLOSED validation, before any other work: a non-finite entry
  //   (recorded GateFailReason::NonFinite) or a non-positive diagonal
  //   entry (recorded GateFailReason::NonPositiveDefinite) rejects the
  //   call — returns false, state/P untouched, lastGpsUpdateKind() ==
  //   Rejected — with NO fallback to the installed R_ (a silent fallback
  //   would hide a bad per-call R behind a plausible statistic).
  //   With the same values as R_ installed, results are bit-identical to
  //   the legacy overload (default R_: both overloads are byte-identical
  //   by construction).
  bool updateWithGPSMeasurements(std::vector<Eigen::Matrix<double, 6, 1>> gps_data,
                                 const Eigen::Matrix<double, 6, 1> &r_diag);
  // Branch taken by the most recent updateWithGPSMeasurements call
  // (Rejected when no GPS update has run yet). Written on every call
  // path, including the early returns.
  GpsUpdateKind lastGpsUpdateKind() { return last_gps_kind_; }
  // --- Gate thresholds + joint-gate record (remediation-plan step 2) ---
  // Per-instance, VALIDATED setters for the two formerly compile-time
  // gate constants: a non-finite or non-positive value is rejected
  // (returns false, the current threshold is kept — log warning). There
  // is no global mutable config: only this instance's state changes.
  // Defaults (never changed by a rejected call):
  //   setChiSq6Dof — coupled GPS chi^2(6) joint gate, default CHI_SQ_6DOF
  //                  (18.0)
  //   setChiSq3Dof — every 3-DOF gate (velocity/ZUPT update and the GPS
  //                  dispatch marginals), default CHI_SQ_3DOF (12.84)
  // At the defaults every gate decision is bit-identical to the
  // pre-setter behavior.
  bool setChiSq6Dof(double chi2);
  bool setChiSq3Dof(double chi2);
  double chiSq6Dof() const { return chi_sq_6dof_; }
  double chiSq3Dof() const { return chi_sq_3dof_; }
  // Statistics of the JOINT gate on the most recent
  // updateWithGPSMeasurements call — the library-computed record the
  // app's --diag sidecar exports (gate_chi2_6dof / gate_fail_reason):
  //   lastGpsCoupledChi2 — the coupled d² the joint gate computed; NaN
  //     when it could not be computed (non-positive-definite or
  //     non-finite S), and NaN before the first GPS update runs.
  //   lastGpsGateFailReason — why the joint gate rejected (None when it
  //     passed or no update has run). Both are reset at the top of every
  //     updateWithGPSMeasurements call, so a call never reads a stale
  //     record from a previous row.
  double lastGpsCoupledChi2() const { return last_gps_coupled_chi2_; }
  GateFailReason lastGpsGateFailReason() const { return last_gps_gate_fail_reason_; }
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
  // Opt-in latitude-aware conversion of the DEFAULT initial covariance P₀
  // (fixed-φ0 policy: ONE reference latitude supplied at init time, never
  // per-row). Reinstalls the library's default P₀ with the horizontal
  // (5 m)² prior converted exactly at φ0: north / Rm(φ0)², east /
  // (Rn(φ0)·cos φ0)² — reading the prior back in metres gives exactly 5 m
  // on both axes at φ0 (the default converts both axes with 1/Re² and is
  // therefore ~3.28 m east at 49°). All non-horizontal entries keep their
  // state-unit default values. Returns false — P untouched — for a
  // non-finite φ0 or |φ0| > π/2 (fail-closed; no silent use of φ0, no
  // silent fall back to the spherical default). Purely opt-in: never
  // calling it leaves P₀ byte-identical to the historical behavior, and
  // this method does NOT change Q or R (the Q/R defaults keep their
  // spherical 1/Re² conversion — supply latitude-aware Q/R through
  // setQMatrix / setRMatrix, in error-state units, if desired). Overrides
  // any P₀ previously installed via setInitialCovariance (call it instead
  // of, or after, that setter at init time).
  bool setLatitudeAwareInitialCovariance(double phi0);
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

  // Shared body of BOTH updateWithGPSMeasurements overloads: `R` is the
  // effective 6x6 measurement noise for this call — the legacy overload
  // passes the installed R_ by const reference (read-only, never
  // modified), the explicit-R overload passes a diagonal matrix built
  // from its validated r_diag. Every R read inside (joint gate, marginal
  // dispatch, gain, Joseph) goes through this one parameter; the R_ member
  // is never written here.
  bool updateWithGPSMeasurementsImpl(std::vector<Eigen::Matrix<double, 6, 1>> gps_data, const Eigen::MatrixXd &R);

  std::unique_ptr<Tracking> tracker_;

  Eigen::VectorXd fixed_error_state_, ins_error_state_, current_error_state_;
  Eigen::MatrixXd fixed_error_state_covariance_, ins_error_state_covariance_, current_state_covariance_;
  std::tuple<Eigen::Vector3d, Eigen::Vector3d, Eigen::Matrix3d> ins_navigation_state_, fixed_navigation_state_,
      current_navigation_state_;
  double azimuth_;

  Eigen::MatrixXd Q_;
  Eigen::MatrixXd R_;
  Eigen::MatrixXd H_;

  bool is_running_;

  // Branch taken by the last updateWithGPSMeasurements (see
  // GpsUpdateKind); written on every call path.
  GpsUpdateKind last_gps_kind_ = GpsUpdateKind::Rejected;

  // Per-instance gate thresholds — defaults are the historical
  // compile-time constants (CHI_SQ_6DOF / CHI_SQ_3DOF); overridden only
  // through the validated setters above (remediation-plan step 2).
  double chi_sq_6dof_ = CHI_SQ_6DOF;
  double chi_sq_3dof_ = CHI_SQ_3DOF;

  // Joint-gate record of the last updateWithGPSMeasurements call (see
  // the public getters above); NaN / None until the first call.
  double last_gps_coupled_chi2_ = std::numeric_limits<double>::quiet_NaN();
  GateFailReason last_gps_gate_fail_reason_ = GateFailReason::None;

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
