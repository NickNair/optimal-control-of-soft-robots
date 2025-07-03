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

// Exponential map hat operator for se(3): returns 4x4 matrix from 6D twist
template <typename Scalar>
Eigen::Matrix<Scalar, 4, 4> hat(const Eigen::Matrix<Scalar, 6, 1>& xi) {
  Eigen::Matrix<Scalar, 3, 1> w = xi.head(3);  // angular
  Eigen::Matrix<Scalar, 3, 1> v = xi.tail(3);  // linear

  Eigen::Matrix<Scalar, 3, 3> w_hat;
  w_hat <<     0, -w(2),  w(1),
           w(2),     0, -w(0),
          -w(1),  w(0),     0;

  Eigen::Matrix<Scalar, 4, 4> xi_hat;
  xi_hat.setZero();
  xi_hat.topLeftCorner(3, 3) = w_hat;
  xi_hat.topRightCorner(3, 1) = v;

  return xi_hat;
}



// Hat operator overload for 3D vectors (for translation vector skew-symmetric matrix)
template <typename Scalar>
Eigen::Matrix<Scalar, 3, 3> hat(const Eigen::Matrix<Scalar, 3, 1>& v) {
  Eigen::Matrix<Scalar, 3, 3> v_hat;
  v_hat <<     0, -v(2),  v(1),
           v(2),     0, -v(0),
          -v(1),  v(0),     0;
  return v_hat;
}

// Adjoint of an SE(3) transformation matrix
template <typename Scalar>
Eigen::Matrix<Scalar, 6, 6> Adj(const Eigen::Matrix<Scalar, 4, 4>& g) {
  Eigen::Matrix<Scalar, 3, 3> R = g.template block<3, 3>(0, 0);  // rotation part
  Eigen::Matrix<Scalar, 3, 1> t = g.template block<3, 1>(0, 3);  // translation part

  Eigen::Matrix<Scalar, 3, 3> t_hat = hat(t);

  Eigen::Matrix<Scalar, 6, 6> Adj;
  Adj.setZero();
  Adj.topLeftCorner(3, 3) = R;
  Adj.bottomLeftCorner(3, 3) = t_hat * R;
  Adj.bottomRightCorner(3, 3) = R;

  return Adj;
}

// Inverse of SE(3) transformation matrix
template <typename Scalar>
Eigen::Matrix<Scalar, 4, 4> ginv(const Eigen::Matrix<Scalar, 4, 4>& g) {
  Eigen::Matrix<Scalar, 3, 3> R = g.template block<3, 3>(0, 0);
  Eigen::Matrix<Scalar, 3, 1> p = g.template block<3, 1>(0, 3);

  Eigen::Matrix<Scalar, 4, 4> g_inv = Eigen::Matrix<Scalar, 4, 4>::Identity();
  g_inv.topLeftCorner(3, 3) = R.transpose();
  g_inv.topRightCorner(3, 1) = -R.transpose() * p;

  return g_inv;
}

template <typename Scalar>
Eigen::Matrix<Scalar, 6, 6> adjCo(const Eigen::Matrix<Scalar, 6, 1>& xi) {
  Eigen::Matrix<Scalar, 3, 1> k = xi.template segment<3>(0);  // rotation
  Eigen::Matrix<Scalar, 3, 1> u = xi.template segment<3>(3);  // translation

  Eigen::Matrix<Scalar, 6, 6> adjco;
  adjco.setZero();

  adjco.template block<3, 3>(0, 0) = hat(k);
  adjco.template block<3, 3>(0, 3) = hat(u);
  adjco.template block<3, 3>(3, 3) = hat(k);

  return adjco;
}

template <typename Scalar>
Eigen::Matrix<Scalar, 6, 6> coAdj(const Eigen::Matrix<Scalar, 4, 4>& g) {
  using Matrix3s = Eigen::Matrix<Scalar, 3, 3>;
  using Matrix6s = Eigen::Matrix<Scalar, 6, 6>;

  // Extract rotation and translation from SE(3) matrix
  Matrix3s R = g.template block<3, 3>(0, 0);
  Eigen::Matrix<Scalar, 3, 1> t = g.template block<3, 1>(0, 3);

  // Compute skew-symmetric matrix (hat operator) of t
  Matrix3s t_hat = hat(t);

  // Construct the adjoint matrix
  Matrix6s CoAdj;
  CoAdj.template block<3, 3>(0, 0) = R;
  CoAdj.template block<3, 3>(0, 3) = t_hat * R;
  CoAdj.template block<3, 3>(3, 0).setZero();
  CoAdj.template block<3, 3>(3, 3) = R;

  return CoAdj;
}

template <typename Scalar>
Eigen::Matrix<Scalar, 6, 6> coadjbar(const Eigen::Matrix<Scalar, 6, 1>& screw) {
  Eigen::Matrix<Scalar, 6, 6> coadjbar;
  coadjbar.setZero();

  coadjbar <<  0,        -screw(2),  screw(1),   0,        -screw(5),  screw(4),
               screw(2),  0,        -screw(0),   screw(5),  0,        -screw(3),
              -screw(1),  screw(0),  0,         -screw(4),  screw(3),  0,
               0,        -screw(5),  screw(4),   0,         0,         0,
               screw(5),  0,        -screw(3),   0,         0,         0,
              -screw(4),  screw(3),  0,          0,         0,         0;

  coadjbar *= static_cast<Scalar>(-1);
  return coadjbar;
}



}  // namespace softrobot
