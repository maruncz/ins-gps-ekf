// Latitude-aware opt-in conversion of the default initial covariance P₀
// (fixed-φ0 policy: ONE reference latitude supplied at init time):
//  1. with the opt-in unused, P₀ is byte-identical to the historical
//     spherical (1/Re²) default — exact-value assertions;
//  2. with φ0 supplied, the horizontal entries match the documented
//     Rm/Rn-exact conversion — north (5 m)²/Rm(φ0)², east
//     (5 m)²/(Rn(φ0)·cos φ0)² — so reading the prior back in metres
//     gives exactly 5 m on both axes at φ0;
//  3. invalid φ0 fails closed (P untouched).

#include "EKF.h"
#include "ErrorStateCovariance.h"
#include "NavigationState.h"
#include <cmath>
#include <gtest/gtest.h>
#include <limits>

namespace {

constexpr double kRe = 6378137.0; // EKF_INS::Utils::Re
constexpr double kE = 0.081819;   // EKF_INS::Utils::e
constexpr double kE2 = kE * kE;
constexpr double kSigmaH2 = 25.0; // (5 m)² horizontal prior

// Independent model of the documented conversion, written out here (the
// test must not merely re-call the library's Utils::Rm/Rn):
//   Rm(φ) — meridian radius: metres per radian of latitude;
//   Rn(φ) — prime-vertical radius; metres per radian of LONGITUDE is
//           Rn(φ)·cos(φ) (the east-axis scale).
double rmModel(double phi) { return kRe * (1.0 - kE2) / std::pow(1.0 - kE2 * std::pow(std::sin(phi), 2), 1.5); }
double rnModel(double phi) { return kRe / std::sqrt(1.0 - kE2 * std::pow(std::sin(phi), 2)); }
double eastPerRadModel(double phi) { return rnModel(phi) * std::cos(phi); }

// Standalone covariance component around a dummy navigation/error state —
// reads the constructor-installed P₀ exactly (no propagation involved).
EKF_INS::ErrorStateCovariance makeCov() {
  auto nav = std::make_shared<EKF_INS::NavigationState>();
  auto es = std::make_shared<EKF_INS::ErrorState>(nav, /*use_azimuth_alignment=*/true);
  return EKF_INS::ErrorStateCovariance(es);
}

TEST(LatitudeInitialCovarianceTest, DefaultIsSphericalAndByteIdenticalWithoutOptIn)
{
  EKF_INS::ErrorStateCovariance cov = makeCov();
  const Eigen::MatrixXd P = cov.getErrorStateCovariance();
  ASSERT_EQ(P.rows(), 15);
  ASSERT_EQ(P.cols(), 15);

  // Exact bits of the historical spherical default (the same expressions
  // the constructor has always used — no opt-in call happened):
  EXPECT_EQ(P(0, 0), std::pow(5.0, 2) * (1.0 / (kRe * kRe))) << "lat variance must stay 25/Re² rad²";
  EXPECT_EQ(P(1, 1), std::pow(5.0, 2) * (1.0 / (kRe * kRe))) << "lon variance must stay 25/Re² rad²";
  EXPECT_EQ(P(2, 2), std::pow(10.0, 2)) << "altitude stays m²";
  EXPECT_EQ(P(3, 3), std::pow(0.5, 2));
  EXPECT_EQ(P(6, 6), std::pow(3.0 * M_PI / 180.0, 2));
  EXPECT_EQ(P(9, 9), std::pow(0.1, 2));
  EXPECT_EQ(P(14, 14), std::pow(0.01, 2));
  // Diagonal matrix — every off-diagonal entry exactly zero.
  for (int i = 0; i < 15; ++i) {
    for (int j = 0; j < 15; ++j) {
      if (i != j) {
        EXPECT_EQ(P(i, j), 0.0) << "off-diagonal (" << i << "," << j << ") must be exactly 0";
      }
    }
  }
}

TEST(LatitudeInitialCovarianceTest, LatitudeAwareConversionMatchesRmAndRnCosModel)
{
  EKF_INS::ErrorStateCovariance cov = makeCov();
  const double phi0 = 49.0 * M_PI / 180.0;
  ASSERT_TRUE(cov.setLatitudeAwareInitialCovariance(phi0));

  const Eigen::MatrixXd P = cov.getErrorStateCovariance();
  const double rm = rmModel(phi0);
  const double east = eastPerRadModel(phi0);

  // Documented convention (see ErrorStateCovariance.h):
  //   north: (5 m)² / Rm(φ0)²
  //   east:  (5 m)² / (Rn(φ0)·cos φ0)²
  EXPECT_DOUBLE_EQ(P(0, 0), kSigmaH2 * (1.0 / (rm * rm))) << "north must use the meridian radius";
  EXPECT_DOUBLE_EQ(P(1, 1), kSigmaH2 * (1.0 / (east * east))) << "east must use Rn·cos(φ0), not Re·cos(φ0)";

  // Physical read-back: exactly (5 m)² on both axes at φ0 — this is what
  // "physically correct north/east variances" means.
  EXPECT_NEAR(std::sqrt(P(0, 0)) * rm, 5.0, 1e-12) << "north prior must read back as 5 m";
  EXPECT_NEAR(std::sqrt(P(1, 1)) * east, 5.0, 1e-12) << "east prior must read back as 5 m";

  // The opt-in must actually take effect (49° ≠ the spherical Re scale)…
  EXPECT_NE(P(0, 0), kSigmaH2 * (1.0 / (kRe * kRe)));
  EXPECT_NE(P(1, 1), kSigmaH2 * (1.0 / (kRe * kRe)));

  // …and change ONLY the two horizontal entries: every other entry is
  // exactly the constructor's default (altitude m², velocity, attitude,
  // biases — no latitude dependence).
  EKF_INS::ErrorStateCovariance reference = makeCov();
  const Eigen::MatrixXd D = reference.getErrorStateCovariance();
  for (int i = 0; i < 15; ++i) {
    for (int j = 0; j < 15; ++j) {
      if ((i == 0 && j == 0) || (i == 1 && j == 1)) {
        continue;
      }
      EXPECT_EQ(P(i, j), D(i, j)) << "entry (" << i << "," << j << ") must be unchanged by the opt-in";
    }
  }
}

TEST(LatitudeInitialCovarianceTest, InvalidLatitudeFailsClosedWithPUntouched)
{
  EKF_INS::ErrorStateCovariance cov = makeCov();
  const Eigen::MatrixXd before = cov.getErrorStateCovariance();

  EXPECT_FALSE(cov.setLatitudeAwareInitialCovariance(std::numeric_limits<double>::quiet_NaN()));
  EXPECT_FALSE(cov.setLatitudeAwareInitialCovariance(std::numeric_limits<double>::infinity()));
  EXPECT_FALSE(cov.setLatitudeAwareInitialCovariance(M_PI / 2.0 + 0.01)); // beyond the pole
  const Eigen::MatrixXd after_rejected = cov.getErrorStateCovariance();
  EXPECT_TRUE((after_rejected.array() == before.array()).all()) << "P must be untouched on rejection";

  // A valid southern-hemisphere latitude is accepted (sin² is symmetric,
  // but the API must not be north-hemisphere-only).
  ASSERT_TRUE(cov.setLatitudeAwareInitialCovariance(-33.0 * M_PI / 180.0));
  const Eigen::MatrixXd P = cov.getErrorStateCovariance();
  const double phi0 = -33.0 * M_PI / 180.0;
  EXPECT_DOUBLE_EQ(P(0, 0), kSigmaH2 * (1.0 / (rmModel(phi0) * rmModel(phi0))));
  EXPECT_DOUBLE_EQ(P(1, 1), kSigmaH2 * (1.0 / (eastPerRadModel(phi0) * eastPerRadModel(phi0))));
}

// Wiring through the EKF facade: the opt-in reaches the tracker's P, and
// the EKF-level validation reports false for bad latitudes.
TEST(LatitudeInitialCovarianceTest, EKFOptInInstallsLatitudeAwareP0)
{
  EKF_INS::EKF ekf;
  ekf.setQMatrix(Eigen::MatrixXd::Zero(15, 15)); // no Q addition during the read step
  const double phi0 = 49.0 * M_PI / 180.0;
  ASSERT_TRUE(ekf.setLatitudeAwareInitialCovariance(phi0));

  ekf.setInitialState(Eigen::Vector3d(phi0, 8.44 * M_PI / 180.0, 300.0), Eigen::Vector3d::Zero(),
                      Eigen::Matrix3d::Identity());
  ekf.start();
  ekf.setForcedDt(1.0e-6);
  ekf.setCovarianceDt(1.0e-6);
  ekf.updateWithInertialMeasurement(Eigen::Vector3d(0.0, 0.0, -9.80665), EKF_INS::ACCELEROMETER);
  ekf.updateWithInertialMeasurement(Eigen::Vector3d::Zero(), EKF_INS::GYRO);

  // One tiny propagation refreshes the read cache; with Q = 0 and
  // dt = 1e-6 it moves P by ≪1e-6 relative, so the exact values are
  // visible within a tight relative tolerance.
  const Eigen::MatrixXd P = ekf.getErrorStateCovariance();
  const double rm = rmModel(phi0);
  const double east = eastPerRadModel(phi0);
  const double expected_n = kSigmaH2 * (1.0 / (rm * rm));
  const double expected_e = kSigmaH2 * (1.0 / (east * east));
  EXPECT_NEAR(P(0, 0), expected_n, expected_n * 1e-6) << "EKF must forward the opt-in to P₀ (north)";
  EXPECT_NEAR(P(1, 1), expected_e, expected_e * 1e-6) << "EKF must forward the opt-in to P₀ (east)";

  // Fail-closed at the EKF facade too (no state change is asserted here —
  // the component-level test above covers P untouched).
  EXPECT_FALSE(ekf.setLatitudeAwareInitialCovariance(std::numeric_limits<double>::quiet_NaN()));
  EXPECT_FALSE(ekf.setLatitudeAwareInitialCovariance(2.0)); // > pi/2
}

// Control for the byte-identical-default guarantee at the EKF level: with
// the opt-in never called, the propagated P₀ stays on the spherical values.
TEST(LatitudeInitialCovarianceTest, EKFWithoutOptInKeepsSphericalP0)
{
  EKF_INS::EKF ekf;
  ekf.setQMatrix(Eigen::MatrixXd::Zero(15, 15));
  const double phi0 = 49.0 * M_PI / 180.0;
  ekf.setInitialState(Eigen::Vector3d(phi0, 8.44 * M_PI / 180.0, 300.0), Eigen::Vector3d::Zero(),
                      Eigen::Matrix3d::Identity());
  ekf.start();
  ekf.setForcedDt(1.0e-6);
  ekf.setCovarianceDt(1.0e-6);
  ekf.updateWithInertialMeasurement(Eigen::Vector3d(0.0, 0.0, -9.80665), EKF_INS::ACCELEROMETER);
  ekf.updateWithInertialMeasurement(Eigen::Vector3d::Zero(), EKF_INS::GYRO);

  const Eigen::MatrixXd P = ekf.getErrorStateCovariance();
  const double spherical = kSigmaH2 * (1.0 / (kRe * kRe));
  EXPECT_NEAR(P(0, 0), spherical, spherical * 1e-6) << "north must stay on the spherical default";
  EXPECT_NEAR(P(1, 1), spherical, spherical * 1e-6) << "lon must stay on the spherical default";
  EXPECT_NEAR(P(2, 2), 100.0, 1e-9) << "altitude unchanged";
}

} // namespace
