// Minimal test helpers (no external test framework needed).
#pragma once

#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <random>
#include <string>

namespace softrobot_test {

inline int& failures() {
  static int n = 0;
  return n;
}

template <typename A, typename B>
void expect_near(const A& a, const B& b, double tol, const std::string& what) {
  const double err = (a - b).cwiseAbs().maxCoeff();
  if (!(err <= tol)) {
    ++failures();
    std::cerr << "FAIL: " << what << "  (max abs error " << err << " > " << tol << ")\n";
  }
}

inline void expect_near(double a, double b, double tol, const std::string& what) {
  if (!(std::abs(a - b) <= tol)) {
    ++failures();
    std::cerr << "FAIL: " << what << "  (" << a << " vs " << b << ")\n";
  }
}

inline void expect_true(bool cond, const std::string& what) {
  if (!cond) {
    ++failures();
    std::cerr << "FAIL: " << what << "\n";
  }
}

inline Eigen::Matrix<double, 6, 1> random_twist(std::mt19937& rng, double scale = 1.0) {
  std::normal_distribution<double> n(0.0, scale);
  Eigen::Matrix<double, 6, 1> v;
  for (int i = 0; i < 6; ++i) v(i) = n(rng);
  return v;
}

inline Eigen::Matrix<double, 6, 1> vee(const Eigen::Matrix4d& M) {
  Eigen::Matrix<double, 6, 1> v;
  v << M(2, 1), M(0, 2), M(1, 0), M(0, 3), M(1, 3), M(2, 3);
  return v;
}

inline int report(const std::string& suite) {
  if (failures() == 0) {
    std::cout << suite << ": all checks passed\n";
    return 0;
  }
  std::cerr << suite << ": " << failures() << " check(s) failed\n";
  return 1;
}

}  // namespace softrobot_test
