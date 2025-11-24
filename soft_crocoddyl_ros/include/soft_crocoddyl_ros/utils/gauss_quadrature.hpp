#pragma once

#include <Eigen/Dense>
#include <cmath>
#include <limits>

namespace softrobot {

template <typename Scalar>
void gaussQuadrature(int N_GQ, Eigen::VectorXd& Xs, Eigen::VectorXd& Ws, int& np) {
  const Scalar a = 0.;
  const Scalar b = 1.;

  const int N = N_GQ - 1;
  const int N1 = N + 1;
  const int N2 = N + 2;

  Eigen::VectorXd xu = Eigen::VectorXd::LinSpaced(N1, -1., 1.);

  Eigen::VectorXd y(N1);

  for (int i = 0; i < N1; ++i) {
    y[i] = std::cos((2 * i + 1) * M_PI / (2 * N + 2)) +
           0.27 / N1 * std::sin(M_PI * xu[i] * N / N2);
  }

  Eigen::MatrixXd L = Eigen::MatrixXd::Zero(N1, N2);
  Eigen::MatrixXd Lp = Eigen::MatrixXd::Zero(N1, N2);
  Eigen::VectorXd temp = Eigen::VectorXd::Zero(N1);

  Eigen::VectorXd y0 = 2. * Eigen::VectorXd::Ones(N1);
  int checkkk =0;
  while ((y - y0).cwiseAbs().maxCoeff() > std::numeric_limits<Scalar>::epsilon()) {


    L.col(0).setOnes();
    Lp.col(0).setZero();

    L.col(1) = y;

    Lp.col(1).setOnes();


    for (int k = 1; k < N1; ++k) {
      L.col(k + 1) = ((2 * k + 1) * y.array() * L.col(k).array() - k * L.col(k - 1).array()).matrix() / (k + 1);
    }


    Eigen::ArrayXd denom = (1. - y.array().square());

    temp = (N2 * (L.col(N1 - 1).array() - y.array() * L.col(N2 - 1).array()) / denom).matrix();
    
    y0 = y;
    

    y = y0 - (L.col(N2 - 1).array() / temp.array()).matrix();
    

  }



  Xs = ((a * (1. - y.array()) + b * (1. + y.array())) / 2.).matrix();
  Eigen::ArrayXd denom = (1. - y.array().square()) * temp.array().square();
  Ws = ((b - a) / denom * std::pow(Scalar(N2) / N1, 2)).matrix();

  // Flip Xs
    Eigen::VectorXd Xs_flipped = Xs.reverse().eval();

    // Resize and insert boundary values
    Eigen::VectorXd Xs_augmented(Xs_flipped.size() + 2);
     Eigen::VectorXd Ws_augmented(Ws.size() + 2);
    
    Xs_augmented[0] = 0.0;                                      // Add 0 at the start

    Xs_augmented.segment(1, Xs.size()) = Xs_flipped;

    Xs_augmented[Xs_augmented.size() - 1] = 1.0;                // Add 1 at the end

     Ws_augmented[0] = 0.0;                                      // Add 0 at the start

    Ws_augmented.segment(1, Xs.size()) = Ws;

    Ws_augmented[Xs_augmented.size() - 1] = 0.0;
    // Overwrite original Xs
    Xs = Xs_augmented;
    Ws = Ws_augmented;


    np = N_GQ + 2;
}

}  // namespace softrobot
