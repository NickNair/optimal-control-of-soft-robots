// Algebraic identities of the SE(3)/se(3) operators in softrobot/utils/adjoint_utils.hpp
// and of the exponential / tangent maps in softrobot/utils/exp_map_T_map_d.hpp.
#include <unsupported/Eigen/MatrixFunctions>

#include "softrobot/utils/adjoint_utils.hpp"
#include "softrobot/utils/exp_map_T_map_d.hpp"
#include "test_utils.hpp"

using namespace softrobot;
using namespace softrobot_test;
using Vec6 = Eigen::Matrix<double, 6, 1>;
using Mat6 = Eigen::Matrix<double, 6, 6>;
using Mat4 = Eigen::Matrix4d;

int main() {
  std::mt19937 rng(42);

  for (int trial = 0; trial < 20; ++trial) {
    const Vec6 a = random_twist(rng);
    const Vec6 b = random_twist(rng);
    const Mat4 g = hat(random_twist(rng)).exp();

    // ad_a b = -ad_b a, and hat(ad_a b) is the matrix commutator [hat a, hat b]
    expect_near(adj_xi(a) * b, -adj_xi(b) * a, 1e-12, "ad is antisymmetric");
    expect_near(hat(Vec6(adj_xi(a) * b)), Mat4(hat(a) * hat(b) - hat(b) * hat(a)), 1e-12,
                "ad matches the Lie bracket");

    // ginv is the group inverse
    expect_near(ginv(g) * g, Mat4::Identity(), 1e-12, "ginv(g) * g = I");

    // Adj(g) xi = vee(g hat(xi) g^-1)
    expect_near(Vec6(Adj(g) * a), vee(g * hat(a) * ginv(g)), 1e-12, "Adj(g) conjugation");

    // Co-adjoint operators are the dual (negative transpose / inverse transpose) maps
    expect_near(coAdj(g), Mat6(Adj(g).inverse().transpose()), 1e-10, "coAdj(g) = Adj(g)^-T");
    expect_near(adjCo(a), Mat6(-adj_xi(a).transpose()), 1e-12, "adjCo(xi) = -ad(xi)^T");
    expect_near(Vec6(coadjbar(b) * a), Vec6(adjCo(a) * b), 1e-12, "coadjbar(F) xi = ad*_xi F");
  }

  // Exponential map and its tangent operator (right trivialisation): dg g^-1 = hat(Tg dOmega)
  for (int trial = 0; trial < 20; ++trial) {
    const Vec6 Omega = random_twist(rng, 0.8);
    const Vec6 Omegad = random_twist(rng);
    Mat4 g;
    Mat6 Tg, Tgd;
    exp_map_T_map_d<double>(Omega, Omegad, g, Tg, Tgd);

    expect_near(g, Mat4(hat(Omega).exp()), 1e-10, "exp map matches matrix exponential");

    const double eps = 1e-6;
    const Mat4 dg = (Mat4(hat(Vec6(Omega + eps * Omegad)).exp()) -
                     Mat4(hat(Vec6(Omega - eps * Omegad)).exp())) / (2 * eps);
    expect_near(vee(dg * ginv(g)), Vec6(Tg * Omegad), 1e-7, "Tg is the tangent of the exp map");

    Mat4 gp, gm;
    Mat6 Tp, Tm, dummy;
    exp_map_T_map_d<double>(Vec6(Omega + eps * Omegad), Omegad, gp, Tp, dummy);
    exp_map_T_map_d<double>(Vec6(Omega - eps * Omegad), Omegad, gm, Tm, dummy);
    expect_near(Tgd, Mat6((Tp - Tm) / (2 * eps)), 1e-6, "Tgd is the time derivative of Tg");
  }

  // Small-angle branch stays consistent with the closed-form expressions
  {
    Vec6 Omega = Vec6::Zero();
    Omega << 1e-7, 0, 0, 0.3, -0.2, 0.1;
    Mat4 g;
    Mat6 Tg, Tgd;
    exp_map_T_map_d<double>(Omega, Vec6::Zero(), g, Tg, Tgd);
    expect_near(g, Mat4(hat(Omega).exp()), 1e-6, "small-angle exp map");
  }

  return report("test_lie_group");
}
