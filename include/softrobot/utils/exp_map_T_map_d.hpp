#pragma once

#include <Eigen/Dense>
#include <cmath>
#include "adjoint_utils.hpp"  // defines adj_xi and hat()

namespace softrobot {

template <typename Scalar>
void exp_map_T_map_d(
    const Eigen::Matrix<Scalar, 6, 1>& Omega,
    const Eigen::Matrix<Scalar, 6, 1>& Omegad,
    Eigen::Matrix<Scalar, 4, 4>& g,
    Eigen::Matrix<Scalar, 6, 6>& Tg,
    Eigen::Matrix<Scalar, 6, 6>& Tgd) {

  using Matrix6 = Eigen::Matrix<Scalar, 6, 6>;

  Eigen::Matrix<Scalar, 3, 1> k = Omega.template head<3>();
  Scalar theta = k.norm();

  Eigen::Matrix<Scalar, 3, 1> kd = Omegad.template head<3>();
  Scalar thetad = (theta > Scalar(1e-10)) ? kd.dot(k) / theta : Scalar(0);

  Eigen::Matrix<Scalar, 4, 4> Omegahat = hat(Omega);
  Matrix6 adjOmega = adj_xi(Omega);
  Matrix6 adjOmegad = adj_xi(Omegad);

  // if (theta <= Scalar(1e-6)) {
  //   g = Eigen::Matrix<Scalar, 4, 4>::Identity() + Omegahat;
  //   Tg = Matrix6::Identity() + Scalar(0.5) * adjOmega;
  //   Tgd = Scalar(0.5) * adjOmegad;
  //   return;
  // }

  if (theta <= Scalar(1e-6))
  {
      g.setIdentity();
      Tg.setIdentity();
      g += Omegahat ;
    //   Eigen::Matrix<Scalar, 4, 1> f;
    //   f << Scalar(0.5), Scalar(1.0 / 6.0), Scalar(1.0 / 24.0), Scalar(1.0 / 120.0);
      Tg  +=0.5 * adjOmega;
      Tgd  = 0.5 * adjOmegad;

    //   for (int i = 0; i < 4; ++i) {
    //       Tg += f(i) * adjOmega.template block<6, 6>(i * 6, 0);
    //       Tgd += f(i) * adjOmegad.template block<6, 6>(i * 6, 0);
    //   }
      return;
  }

  // Precomputations
  auto Omegahat2 = Omegahat * Omegahat;
  auto Omegahat3 = Omegahat2 * Omegahat;

  auto adjO2 = adjOmega * adjOmega;
  auto adjO3 = adjO2 * adjOmega;
  auto adjO4 = adjO3 * adjOmega;

  auto adjOd2 = adjOmegad * adjOmega + adjOmega * adjOmegad;
  auto adjOd3 = adjOd2 * adjOmega + adjO2 * adjOmegad;
  auto adjOd4 = adjOd3 * adjOmega + adjO3 * adjOmegad;

  Scalar tp2 = theta * theta;
  Scalar tp3 = tp2 * theta;
  Scalar tp4 = tp3 * theta;
  Scalar tp5 = tp4 * theta;
  Scalar tp6 = tp5 * theta;

  Scalar sintheta = std::sin(theta);
  Scalar costheta = std::cos(theta);

  Scalar t1 = theta * sintheta;
  Scalar t2 = theta * costheta;
  Scalar t3 = -8 + (8 - tp2) * costheta + 5 * t1;
  Scalar t4 = -8 * theta + (15 - tp2) * sintheta - 7 * t2;

  Scalar t5 = (4 - 4 * costheta - t1) / (2 * tp2);
  Scalar t6 = (4 * theta - 5 * sintheta + t2) / (2 * tp3);
  Scalar t7 = (2 - 2 * costheta - t1) / (2 * tp4);
  Scalar t8 = (2 * theta - 3 * sintheta + t2) / (2 * tp5);

  // g: SE(3)
  g = Eigen::Matrix<Scalar, 4, 4>::Identity() +
      Omegahat +
      (1 - costheta) / tp2 * Omegahat2 +
      (theta - sintheta) / tp3 * Omegahat3;

  // Tg
  Tg = Matrix6::Identity() +
       t5 * adjOmega +
       t6 * adjO2 +
       t7 * adjO3 +
       t8 * adjO4;

  // Tgd
  Tgd = (thetad * t3 / (2 * tp3)) * adjOmega +
        t5 * adjOmegad +
        (thetad * t4 / (2 * tp4)) * adjO2 +
        t6 * adjOd2 +
        (thetad * t3 / (2 * tp5)) * adjO3 +
        t7 * adjOd3 +
        (thetad * t4 / (2 * tp6)) * adjO4 +
        t8 * adjOd4;
}

}  // namespace softrobot
