//
// Created by Or Salmon on 18/05/18.
//

#ifndef EKF_INS_UTILS_H
#define EKF_INS_UTILS_H

#include <Eigen/Eigen>
#include <math.h>
#include <iostream>

namespace EKF_INS {
class Utils {
 public:
  static inline double Rm(double phi) {
    return (Re * (1 - e2) /
        std::pow(1 - e2 * std::pow(std::sin(phi), 2), 1.5));
  }

  static inline double Rn(double phi) {
    return (Re / std::sqrt(1 - e2 * std::pow(std::sin(phi), 2)));
  }

  static void toSkewSymmetricMatrix(Eigen::Matrix3d &M, Eigen::Vector3d &v) {
    M << 0, -v(2), v(1), v(2), 0, -v(0), -v(1), v(0), 0;
  }

  static inline double constrainAngleDegree(double x) {
    x = std::fmod(x, 360);
    if (x < 0)
      x += 360;
    return x;
  }

  static inline double degreeToRadian(double x) {
    return constrainAngleDegree(x) * M_PI / 180.0;
  }

  static inline double radianToDegree(double x) {
    return x * 180.0 / M_PI;
  }

  static Eigen::Vector3d toEulerAngles(Eigen::Matrix3d T) {
    Eigen::Vector3d eulerAngles;
    eulerAngles = T.eulerAngles(0, 1, 2);
    return eulerAngles;
  }

  // Stable yaw extraction from a body->NED DCM. Unlike Eigen's
  // eulerAngles(), which picks from ambiguous solution branches and can
  // flip 180° for near-straight motion (zero roll/pitch excitation),
  // atan2 on the first two elements of the first column is continuous and
  // branch-free (matches Utils::toRotationMatrix with roll=pitch=0, i.e.
  // T = Rz(yaw)).
  static inline double yawFromDcm(const Eigen::Matrix3d &T) {
    return std::atan2(T(1, 0), T(0, 0));
  }

  static Eigen::Matrix3d toRotationMatrix(Eigen::Vector3d eulerAngles) {
    Eigen::Matrix3d M;
    M = Eigen::AngleAxisd(eulerAngles(ROLL), Eigen::Vector3d::UnitX())
        * Eigen::AngleAxisd(eulerAngles(PITCH), Eigen::Vector3d::UnitY())
        * Eigen::AngleAxisd(eulerAngles(YAW), Eigen::Vector3d::UnitZ());
    return M;
  }

  static Eigen::Vector3d fromENUtoNED(Eigen::Vector3d enu) {
    Eigen::Matrix3d T;
    T << 1, 0, 0, 0, -1, 0, 0, 0, -1;

    Eigen::Vector3d ned;
    ned = T * enu;
    return ned;
  }

  template<class T>
  static T calcMeanVector(const std::vector<T> &measurements) {
    T mean;
    mean.setZero();
    for (int n = 0; n < measurements.size(); ++n) {
      for (int i = 0; i < mean.rows(); ++i) {
        mean(i) = mean(i) + 1.0 / (n + 1) * (measurements.at(n)(i) - mean(i));
      }
    }
    return mean;
  }

  static constexpr double Re = 6378.137E3; // Earth semi-major axis [m]
  static constexpr double e = 0.081819;    // Earth eccentricity
  static constexpr double e2 = e * e;
  static constexpr double omega_ei = 7.292E-05; // Earth turn rate [rad/s]
  static constexpr double g = 9.80665;          // Gravity of Earth [m/s^2]

  enum Euler { ROLL, PITCH, YAW };

  struct FullNavigationState {
    Eigen::Vector3d p_n;
    Eigen::Vector3d v_n;
    Eigen::Matrix3d T_bn;
  };
};
} // namespace EKF_INS

#endif // EKF_INS_UTILS_H
