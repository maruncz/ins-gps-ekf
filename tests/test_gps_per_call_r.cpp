// Per-call-R overload of EKF::updateWithGPSMeasurements (default-OFF API):
//  1. passing the same values as the installed R_ must be BIT-identical to
//     the legacy overload — joint accept, joint-reject dispatch to each
//     marginal branch, and back-to-back GPS calls;
//  2. the explicit R must NOT leak: after an explicit-R call a subsequent
//     legacy call still uses R_ (bit-identical to two legacy calls);
//  3. an invalid explicit R (NaN / zero / negative diagonal) fails closed —
//     false, state/P untouched, gate record consistent with the existing
//     non-finite / non-positive-definite conventions, NO fallback to R_.

#include "EKF.h"
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <tuple>
#include <vector>

namespace {

constexpr double kRe = 6378137.0; // EKF_INS::Utils::Re (library units)

// Library-default R diagonal (EKF constructor) — passed explicitly to the
// overload under test so "the same values as the installed R_" is exact.
const Eigen::Matrix<double, 6, 1> kDefaultR = (Eigen::Matrix<double, 6, 1>() << 2.0e-9, 2.0e-9, 64.0, 0.09, 0.09,
                                               0.25)
                                                  .finished();
// 100x the default — a value that must affect an explicit-R call and must
// never be seen by a later legacy call (leak test).
const Eigen::Matrix<double, 6, 1> kInflatedR = (Eigen::Matrix<double, 6, 1>() << 2.0e-7, 2.0e-7, 6400.0, 0.9, 0.9,
                                                2.5)
                                                   .finished();

const Eigen::Vector3d kP0(49.0 * M_PI / 180.0, 8.44 * M_PI / 180.0, 300.0);

using GpsFix = Eigen::Matrix<double, 6, 1>;

// Fresh primed filter with hand-computable diagonal P₀ and near-zero Q
// (same fixture style as the consuming repo's gate tests): one tiny IMU
// step so the caches hold the state/P, then GPS calls see a deterministic
// diagonal covariance.
void primeEkf(EKF_INS::EKF &ekf, const Eigen::Vector3d &v0) {
  Eigen::MatrixXd P0 = Eigen::MatrixXd::Identity(15, 15) * 1.0e-6;
  P0(0, 0) = P0(1, 1) = 2.0e-9; // rad² — same as the default R_pos
  P0(2, 2) = 64.0;              // m²
  P0(3, 3) = P0(4, 4) = P0(5, 5) = 0.25;
  ekf.setInitialCovariance(P0);
  ekf.setQMatrix(Eigen::MatrixXd::Identity(15, 15) * 1.0e-15);
  ekf.setInitialState(kP0, v0, Eigen::Matrix3d::Identity());
  ekf.start();
  ekf.setForcedDt(1.0e-3);
  ekf.setCovarianceDt(1.0e-3);
  ekf.updateWithInertialMeasurement(Eigen::Vector3d(0.0, 0.0, -9.80665), EKF_INS::ACCELEROMETER);
  ekf.updateWithInertialMeasurement(Eigen::Vector3d::Zero(), EKF_INS::GYRO);
}

struct Snapshot {
  bool ok = false;
  EKF_INS::GpsUpdateKind kind = EKF_INS::GpsUpdateKind::Rejected;
  EKF_INS::GateFailReason reason = EKF_INS::GateFailReason::None;
  double chi2 = std::numeric_limits<double>::quiet_NaN();
  Eigen::Vector3d p = Eigen::Vector3d::Zero();
  Eigen::Vector3d v = Eigen::Vector3d::Zero();
  Eigen::Matrix3d T = Eigen::Matrix3d::Identity();
  Eigen::MatrixXd P;
};

Snapshot snap(EKF_INS::EKF &ekf, bool ok) {
  Snapshot s;
  s.ok = ok;
  s.kind = ekf.lastGpsUpdateKind();
  s.reason = ekf.lastGpsGateFailReason();
  s.chi2 = ekf.lastGpsCoupledChi2();
  std::tie(s.p, s.v, s.T) = ekf.getNavigationState();
  s.P = ekf.getErrorStateCovariance();
  return s;
}

// Exact (bit-level) comparison of two runs: every observable — return
// value, branch, gate record, statistic, state and covariance — must be
// identical, not merely close.
void expectBitIdentical(const Snapshot &a, const Snapshot &b) {
  EXPECT_EQ(a.ok, b.ok) << "return value must match";
  EXPECT_EQ(a.kind, b.kind) << "dispatch branch must match";
  EXPECT_EQ(a.reason, b.reason) << "gate-fail reason must match";
  if (std::isnan(a.chi2) || std::isnan(b.chi2)) {
    EXPECT_TRUE(std::isnan(a.chi2) && std::isnan(b.chi2)) << "NaN-ness of the joint statistic must match";
  } else {
    EXPECT_EQ(a.chi2, b.chi2) << "joint statistic must be bit-identical";
  }
  EXPECT_TRUE((a.p.array() == b.p.array()).all()) << "position must be bit-identical";
  EXPECT_TRUE((a.v.array() == b.v.array()).all()) << "velocity must be bit-identical";
  EXPECT_TRUE((a.T.array() == b.T.array()).all()) << "attitude must be bit-identical";
  ASSERT_EQ(a.P.rows(), b.P.rows()) << "covariance shape must match";
  ASSERT_EQ(a.P.cols(), b.P.cols()) << "covariance shape must match";
  EXPECT_TRUE((a.P.array() == b.P.array()).all()) << "covariance must be bit-identical";
}

// Same state/P before two calls, but only the SNAPSHOT members that must be
// untouched by a rejected call (state and covariance; the gate record is
// expected to change — that is the rejection being reported).
void expectStateUntouched(const Snapshot &before, const Snapshot &after) {
  EXPECT_TRUE((before.p.array() == after.p.array()).all()) << "position must be untouched";
  EXPECT_TRUE((before.v.array() == after.v.array()).all()) << "velocity must be untouched";
  EXPECT_TRUE((before.T.array() == after.T.array()).all()) << "attitude must be untouched";
  ASSERT_EQ(before.P.rows(), after.P.rows());
  ASSERT_EQ(before.P.cols(), after.P.cols());
  EXPECT_TRUE((before.P.array() == after.P.array()).all()) << "covariance must be untouched";
}

// ====================================================================
// 1. Equivalence: explicit R = installed R_ ⇒ bit-identical to legacy.
// ====================================================================

TEST(PerCallRTest, ExplicitREqualsInstalledR_JointAccept)
{
  EKF_INS::EKF legacy_ekf, explicit_ekf;
  primeEkf(legacy_ekf, Eigen::Vector3d::Zero());
  primeEkf(explicit_ekf, Eigen::Vector3d::Zero());

  // Small innovation → the coupled gate passes → joint correction.
  GpsFix gps;
  gps << kP0(0) + 50.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;

  const bool ok_l = legacy_ekf.updateWithGPSMeasurements({gps});
  const bool ok_e = explicit_ekf.updateWithGPSMeasurements({gps}, kDefaultR);

  const Snapshot sl = snap(legacy_ekf, ok_l);
  const Snapshot se = snap(explicit_ekf, ok_e);
  ASSERT_TRUE(sl.ok) << "scenario must actually exercise the joint-accept path";
  ASSERT_EQ(sl.kind, EKF_INS::GpsUpdateKind::Joint);
  expectBitIdentical(sl, se);
}

TEST(PerCallRTest, ExplicitREqualsInstalledR_JointRejectPositionOnlyDispatch)
{
  EKF_INS::EKF legacy_ekf, explicit_ekf;
  // 10 m/s north: the velocity marginal fails (d² = 100/0.34 ≈ 294 >
  // 12.84) while the position innovation is zero — the joint gate rejects
  // on its statistic and dispatch must take the POSITION-ONLY branch.
  primeEkf(legacy_ekf, Eigen::Vector3d(10.0, 0.0, 0.0));
  primeEkf(explicit_ekf, Eigen::Vector3d(10.0, 0.0, 0.0));

  GpsFix gps;
  gps << kP0(0), kP0(1), kP0(2), 0.0, 0.0, 0.0;

  const bool ok_l = legacy_ekf.updateWithGPSMeasurements({gps});
  const bool ok_e = explicit_ekf.updateWithGPSMeasurements({gps}, kDefaultR);

  const Snapshot sl = snap(legacy_ekf, ok_l);
  const Snapshot se = snap(explicit_ekf, ok_e);
  ASSERT_TRUE(sl.ok) << "scenario must actually exercise the position-only branch";
  ASSERT_EQ(sl.kind, EKF_INS::GpsUpdateKind::PositionOnly);
  ASSERT_EQ(sl.reason, EKF_INS::GateFailReason::OverThreshold);
  expectBitIdentical(sl, se);
}

TEST(PerCallRTest, ExplicitREqualsInstalledR_JointRejectVelocityOnlyDispatch)
{
  EKF_INS::EKF legacy_ekf, explicit_ekf;
  // 2000 m north position innovation: d² = (2000/Re)²/4e-9 ≈ 24.6 > 18
  // (joint rejects) and > 12.84 (position marginal fails) while the
  // velocity innovation is zero → VELOCITY-ONLY dispatch branch.
  primeEkf(legacy_ekf, Eigen::Vector3d::Zero());
  primeEkf(explicit_ekf, Eigen::Vector3d::Zero());

  GpsFix gps;
  gps << kP0(0) + 2000.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;

  const bool ok_l = legacy_ekf.updateWithGPSMeasurements({gps});
  const bool ok_e = explicit_ekf.updateWithGPSMeasurements({gps}, kDefaultR);

  const Snapshot sl = snap(legacy_ekf, ok_l);
  const Snapshot se = snap(explicit_ekf, ok_e);
  ASSERT_TRUE(sl.ok) << "scenario must actually exercise the velocity-only branch";
  ASSERT_EQ(sl.kind, EKF_INS::GpsUpdateKind::VelocityOnly);
  ASSERT_EQ(sl.reason, EKF_INS::GateFailReason::OverThreshold);
  expectBitIdentical(sl, se);
}

TEST(PerCallRTest, ExplicitREqualsInstalledR_BackToBackGpsCalls)
{
  EKF_INS::EKF legacy_ekf, explicit_ekf;
  primeEkf(legacy_ekf, Eigen::Vector3d::Zero());
  primeEkf(explicit_ekf, Eigen::Vector3d::Zero());

  GpsFix gps1, gps2;
  gps1 << kP0(0) + 1500.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;
  gps2 << kP0(0) + 1900.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;

  const bool ok_l1 = legacy_ekf.updateWithGPSMeasurements({gps1});
  const bool ok_e1 = explicit_ekf.updateWithGPSMeasurements({gps1}, kDefaultR);
  expectBitIdentical(snap(legacy_ekf, ok_l1), snap(explicit_ekf, ok_e1));

  // No IMU step in between — the second call must refresh from the first
  // correction's state/P, identically for both overloads.
  const bool ok_l2 = legacy_ekf.updateWithGPSMeasurements({gps2});
  const bool ok_e2 = explicit_ekf.updateWithGPSMeasurements({gps2}, kDefaultR);
  const Snapshot sl2 = snap(legacy_ekf, ok_l2);
  const Snapshot se2 = snap(explicit_ekf, ok_e2);
  ASSERT_TRUE(sl2.ok) << "second back-to-back call must apply (fresh-state semantics)";
  expectBitIdentical(sl2, se2);
}

// ====================================================================
// 2. No leak: the explicit R is used only within its own call.
// ====================================================================

TEST(PerCallRTest, ExplicitRDoesNotLeakIntoSubsequentLegacyCalls)
{
  EKF_INS::EKF explicit_first, install_echo;
  primeEkf(explicit_first, Eigen::Vector3d::Zero());
  primeEkf(install_echo, Eigen::Vector3d::Zero());

  GpsFix gps1, gps2;
  gps1 << kP0(0) + 100.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;
  gps2 << kP0(0) + 150.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;

  // Call 1 — the SAME effective R through the two different mechanisms:
  // explicit per-call (left) vs installed member (right). Both must be
  // bit-identical, so both filters reach the same state, and the small
  // statistic proves the inflated R was really in effect (the default R
  // would give ≈ 0.062, the inflated ≈ 0.0012).
  const bool ok_x1 = explicit_first.updateWithGPSMeasurements({gps1}, kInflatedR);
  install_echo.setRMatrix(kInflatedR.asDiagonal());
  const bool ok_y1 = install_echo.updateWithGPSMeasurements({gps1});
  const Snapshot sx1 = snap(explicit_first, ok_x1);
  const Snapshot sy1 = snap(install_echo, ok_y1);
  ASSERT_TRUE(sx1.ok);
  ASSERT_TRUE(sy1.ok);
  ASSERT_FALSE(std::isnan(sx1.chi2));
  EXPECT_LT(sx1.chi2, 0.01) << "fixture: inflated R must visibly shrink the statistic";
  expectBitIdentical(sx1, sy1);

  // Call 2 — LEGACY on both. Left: R_ must still be the library default
  // (the explicit call must not have persisted into the member). Right:
  // the default R_ is reinstalled explicitly. Bit-identical results ⇒
  // the explicit call left R_ untouched.
  install_echo.setRMatrix(kDefaultR.asDiagonal());
  const bool ok_x2 = explicit_first.updateWithGPSMeasurements({gps2});
  const bool ok_y2 = install_echo.updateWithGPSMeasurements({gps2});
  expectBitIdentical(snap(explicit_first, ok_x2), snap(install_echo, ok_y2));
}

// ====================================================================
// 3. Invalid explicit R → fail-closed reject, no fallback to R_.
// ====================================================================

TEST(PerCallRTest, ExplicitRNonFiniteFailsClosedAndKeepsRecordConsistent)
{
  EKF_INS::EKF ekf;
  primeEkf(ekf, Eigen::Vector3d::Zero());
  GpsFix gps;
  gps << kP0(0) + 50.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;

  // A successful call first, so a stale finite statistic exists to be
  // reset by the rejected call.
  ASSERT_TRUE(ekf.updateWithGPSMeasurements({gps}));
  const Snapshot before = snap(ekf, true);
  ASSERT_FALSE(std::isnan(before.chi2));

  Eigen::Matrix<double, 6, 1> r = kDefaultR;
  r(2) = std::numeric_limits<double>::quiet_NaN(); // non-finite altitude variance
  EXPECT_FALSE(ekf.updateWithGPSMeasurements({gps}, r));

  const Snapshot after = snap(ekf, false);
  EXPECT_EQ(after.kind, EKF_INS::GpsUpdateKind::Rejected);
  EXPECT_EQ(after.reason, EKF_INS::GateFailReason::NonFinite);
  EXPECT_TRUE(std::isnan(after.chi2)) << "the joint statistic must be reset, not stale";
  expectStateUntouched(before, after);

  // No silent fallback and no corruption: a subsequent LEGACY call still
  // works with the installed R_.
  EXPECT_TRUE(ekf.updateWithGPSMeasurements({gps}));
  EXPECT_EQ(ekf.lastGpsUpdateKind(), EKF_INS::GpsUpdateKind::Joint);
}

TEST(PerCallRTest, ExplicitRNonPositiveDiagonalFailsClosed)
{
  for (const double bad : {0.0, -1.0e-12}) {
    EKF_INS::EKF ekf;
    primeEkf(ekf, Eigen::Vector3d::Zero());
    GpsFix gps;
    gps << kP0(0) + 50.0 / kRe, kP0(1), kP0(2), 0.0, 0.0, 0.0;
    const Snapshot before = snap(ekf, false);

    Eigen::Matrix<double, 6, 1> r = kDefaultR;
    r(4) = bad; // one non-positive diagonal entry (negative OR zero)
    EXPECT_FALSE(ekf.updateWithGPSMeasurements({gps}, r)) << "bad value " << bad;

    const Snapshot after = snap(ekf, false);
    EXPECT_EQ(after.kind, EKF_INS::GpsUpdateKind::Rejected) << "bad value " << bad;
    EXPECT_EQ(after.reason, EKF_INS::GateFailReason::NonPositiveDefinite) << "bad value " << bad;
    EXPECT_TRUE(std::isnan(after.chi2)) << "bad value " << bad;
    expectStateUntouched(before, after);

    // The installed R_ is still intact and usable.
    EXPECT_TRUE(ekf.updateWithGPSMeasurements({gps})) << "bad value " << bad;
    EXPECT_EQ(ekf.lastGpsUpdateKind(), EKF_INS::GpsUpdateKind::Joint) << "bad value " << bad;
  }
}

} // namespace
