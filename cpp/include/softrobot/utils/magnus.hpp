#pragma once

#include <Eigen/Dense>
#include <vector>
#include "adjoint_utils.hpp"  // assuming adj_xi is defined here

namespace softrobot {

template <typename Scalar>
struct SoftLinkParams {
  std::vector<Eigen::Matrix<Scalar, 6, Eigen::Dynamic>> B_matrices;
  Eigen::Matrix<Scalar, 6, 1> xi_star;
};

template <typename Scalar>
void Magnus(
    Scalar h,
    const Eigen::Matrix<Scalar, 6, Eigen::Dynamic>& B_Z1,
    const Eigen::Matrix<Scalar, 6, Eigen::Dynamic>& B_Z2,
    Eigen::Matrix<Scalar, 6, 1>& xi1,
    Eigen::Matrix<Scalar, 6, 1>& xi2,
    Eigen::Matrix<Scalar, 6, 1>& xi1d,
    Eigen::Matrix<Scalar, 6, 1>& xi2d,
    Eigen::Matrix<Scalar, 6, 1>& omega,
    Eigen::Matrix<Scalar, 6, 1>& omegad,
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic>& Z_h) {

  
  // Magnus expansion
  omega = (h / 2.) * (xi1 + xi2) + 
          (std::sqrt(3.) * h * h / 12.) * (adj_xi(xi1) * xi2);

  omegad = (h / 2.) * (xi1d + xi2d) +
           (std::sqrt(3.) * h * h / 12.) * (adj_xi(xi1) * xi2d - adj_xi(xi2) * xi1d);

  Z_h = (h / 2.) * (B_Z1 + B_Z2) + 
        (std::sqrt(3.) * h * h / 12.) * (adj_xi(xi1) * B_Z2 - adj_xi(xi2) * B_Z1);
}

}  // namespace softrobot
