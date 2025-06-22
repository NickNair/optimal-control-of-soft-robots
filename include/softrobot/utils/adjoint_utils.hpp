#pragma once

#include <Eigen/Dense>

namespace softrobot {

// Adjoint representation of se(3): maps a 6D twist to a 6x6 matrix
// twist ξ = [ω; v], where ω is angular velocity, v is linear velocity
template <typename Scalar>
Eigen::Matrix<Scalar, 6, 6> adj_xi(const Eigen::Matrix<Scalar, 6, 1>& xi) {
  Eigen::Matrix<Scalar, 3, 1> w = xi.head(3);   // angular part
  Eigen::Matrix<Scalar, 3, 1> v = xi.tail(3);   // linear part

  Eigen::Matrix<Scalar, 3, 3> w_hat;
  w_hat <<     0, -w(2),  w(1),
           w(2),     0, -w(0),
          -w(1),  w(0),     0;

  Eigen::Matrix<Scalar, 3, 3> v_hat;
  v_hat <<     0, -v(2),  v(1),
           v(2),     0, -v(0),
          -v(1),  v(0),     0;

  Eigen::Matrix<Scalar, 6, 6> ad;
  ad.setZero();
  ad.topLeftCorner(3, 3) = w_hat;
  ad.bottomLeftCorner(3, 3) = v_hat;
  ad.bottomRightCorner(3, 3) = w_hat;

  return ad;
}

}  // namespace softrobot
