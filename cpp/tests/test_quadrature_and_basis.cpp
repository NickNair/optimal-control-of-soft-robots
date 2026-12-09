// Gauss quadrature, Legendre strain basis and the 4th-order Magnus (Zanna) step.
#include "softrobot/utils/gauss_quadrature.hpp"
#include "softrobot/utils/magnus.hpp"
#include "test_utils.hpp"

using namespace softrobot;
using namespace softrobot_test;

int main() {
  // gaussQuadrature: N interior Legendre-Gauss points on [0, 1], padded with the two end points
  for (int n_gq : {2, 3, 5, 8}) {
    Eigen::VectorXd Xs, Ws;
    int np = 0;
    gaussQuadrature<double>(n_gq, Xs, Ws, np);
    const std::string tag = "N_GQ=" + std::to_string(n_gq) + ": ";

    expect_true(np == n_gq + 2 && Xs.size() == np && Ws.size() == np, tag + "sizes");
    expect_near(Xs(0), 0.0, 0.0, tag + "first node is 0");
    expect_near(Xs(np - 1), 1.0, 0.0, tag + "last node is 1");
    expect_near(Ws(0) + Ws(np - 1), 0.0, 0.0, tag + "end nodes carry no weight");
    bool increasing = true;
    for (int i = 1; i < np; ++i) increasing &= Xs(i) > Xs(i - 1);
    expect_true(increasing, tag + "nodes are increasing");

    // Exact for polynomials up to degree 2N-1
    for (int k = 0; k <= 2 * n_gq - 1; ++k) {
      const double approx = (Ws.array() * Xs.array().pow(k)).sum();
      expect_near(approx, 1.0 / (k + 1), 1e-12, tag + "integrates x^" + std::to_string(k));
    }
  }

  // B_LegendrePolynomial: bending about y with a 2nd-order basis -> P0, P1, P2 of (2X - 1)
  {
    Eigen::Matrix<double, 6, 1> Bdof, Bodr;
    Bdof << 0, 1, 0, 0, 0, 0;
    Bodr << 0, 2, 0, 0, 0, 0;
    for (double X : {0.0, 0.25, 0.5, 0.9, 1.0}) {
      const auto B = B_LegendrePolynomial<double>(X, Bdof, Bodr);
      const double x = 2 * X - 1;
      Eigen::Matrix<double, 6, 3> expected = Eigen::Matrix<double, 6, 3>::Zero();
      expected.row(1) << 1.0, x, 0.5 * (3 * x * x - 1);
      expect_true(B.cols() == 3, "Legendre basis has 3 columns");
      expect_near(B, expected, 1e-14, "Legendre basis at X=" + std::to_string(X));
    }
  }

  // Magnus step with a constant strain field reduces to Omega = h * xi, Z = h * B
  {
    std::mt19937 rng(7);
    const double h = 0.13;
    Eigen::Matrix<double, 6, 1> xi = random_twist(rng), xid = random_twist(rng);
    Eigen::Matrix<double, 6, Eigen::Dynamic> B = Eigen::Matrix<double, 6, Eigen::Dynamic>::Random(6, 3);
    Eigen::Matrix<double, 6, 1> xi1 = xi, xi2 = xi, xi1d = xid, xi2d = xid, omega, omegad;
    Eigen::Matrix<double, 6, Eigen::Dynamic> Z;
    Magnus<double>(h, B, B, xi1, xi2, xi1d, xi2d, omega, omegad, Z);
    expect_near(omega, Eigen::Matrix<double, 6, 1>(h * xi), 1e-14, "Magnus: constant strain");
    expect_near(Z, Eigen::Matrix<double, 6, Eigen::Dynamic>(h * B), 1e-14, "Magnus: constant basis");
    // omegad = d/dt omega for xi(t) = xi + t * xid at both points
    const double eps = 1e-6;
    Eigen::Matrix<double, 6, 1> a1 = xi + eps * xid, a2 = xi + eps * xid, m1 = xi - eps * xid, m2 = xi - eps * xid;
    Eigen::Matrix<double, 6, 1> op, om, tmp;
    Eigen::Matrix<double, 6, Eigen::Dynamic> Ztmp;
    Magnus<double>(h, B, B, a1, a2, xi1d, xi2d, op, tmp, Ztmp);
    Magnus<double>(h, B, B, m1, m2, xi1d, xi2d, om, tmp, Ztmp);
    expect_near(omegad, Eigen::Matrix<double, 6, 1>((op - om) / (2 * eps)), 1e-8, "Magnus: omegad");
  }

  return report("test_quadrature_and_basis");
}
