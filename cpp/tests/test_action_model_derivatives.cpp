// Analytical derivatives of the soft-robot action models (calcDiff) against
// Crocoddyl's finite-difference ActionModelNumDiff. Needs Crocoddyl.
//
// Errors are normalised by the largest entry of each finite-difference matrix. The GVS models
// currently agree to ~2e-4 in the acceleration rows of Fx (a small, step-size-independent
// residual of the analytical derivative formulas), so the tolerance is 1e-3. That still
// catches real wiring errors: e.g. the R-SIP bug that counted the first Gauss point's inertia
// twice at the joint gave errors of 5e-3 (Fx) and 8e-3 (Fu).
#include <crocoddyl/core/numdiff/action.hpp>

#include "softrobot/action_model_inverted_pendulum.hpp"
#include "softrobot/action_model_r_soft_link.hpp"
#include "softrobot/action_model_soft_link.hpp"
#include "test_utils.hpp"

using namespace crocoddyl;
using namespace softrobot_test;

namespace {

Eigen::Matrix4d upright_base() {
  Eigen::Matrix4d g = Eigen::Matrix4d::Identity();
  g.col(0) << 0.0, 0.0, 1.0, 0.0;
  g.col(2) << -1.0, 0.0, 0.0, 0.0;
  return g;
}

// Compares the dynamics Jacobians (Fx, Fu) and cost gradients (Lx, Lu) at random points.
void check_model(const softrobot::shared_ptr<ActionModelAbstract>& model, const std::string& name,
                 double tol, double state_scale = 1.0) {
  auto numdiff = softrobot::make_shared<ActionModelNumDiff>(model, false);
  auto data = model->createData();
  auto ndata = numdiff->createData();

  std::mt19937 rng(3);
  std::normal_distribution<double> n(0.0, 1.0);
  for (int trial = 0; trial < 5; ++trial) {
    Eigen::VectorXd x(model->get_state()->get_nx()), u(model->get_nu());
    for (int i = 0; i < x.size(); ++i) x(i) = state_scale * n(rng);
    for (int i = 0; i < u.size(); ++i) u(i) = n(rng);

    model->calc(data, x, u);
    model->calcDiff(data, x, u);
    numdiff->calc(ndata, x, u);
    numdiff->calcDiff(ndata, x, u);

    const std::string tag = name + " trial " + std::to_string(trial) + ": ";
    const double fx_scale = std::max(1.0, ndata->Fx.cwiseAbs().maxCoeff());
    const double fu_scale = std::max(1.0, ndata->Fu.cwiseAbs().maxCoeff());
    const double lx_scale = std::max(1.0, ndata->Lx.cwiseAbs().maxCoeff());
    expect_near(Eigen::MatrixXd(data->Fx / fx_scale), Eigen::MatrixXd(ndata->Fx / fx_scale), tol, tag + "Fx");
    expect_near(Eigen::MatrixXd(data->Fu / fu_scale), Eigen::MatrixXd(ndata->Fu / fu_scale), tol, tag + "Fu");
    expect_near(Eigen::VectorXd(data->Lx / lx_scale), Eigen::VectorXd(ndata->Lx / lx_scale), tol, tag + "Lx");
    expect_near(Eigen::VectorXd(data->Lu), Eigen::VectorXd(ndata->Lu), tol, tag + "Lu");
  }
}

}  // namespace

int main() {
  check_model(softrobot::make_shared<ActionModelInvertedPendulumTpl<double>>(), "inverted pendulum", 1e-5);

  // Soft inverted pendulum (SIP), affine curvature: same set-up as the paper (Sec. IV)
  {
    SoftLinkParams<double> p;
    p.ndof = 2;
    p.np = 10;
    p.nu = 1;
    p.dt = 0.01;
    p.mass_density = 1e3;
    p.radius = 0.03;
    p.stiffness = 1e6;
    p.damping = 1e4;
    p.g_init = upright_base();
    p.compute_B = [](double x) {
      Eigen::Matrix<double, 6, Eigen::Dynamic> B = Eigen::Matrix<double, 6, Eigen::Dynamic>::Zero(6, 2);
      B(1, 0) = 1.0;
      B(1, 1) = x;
      return B;
    };
    p.xi_star << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    check_model(softrobot::make_shared<ActionModelSoftLinkTpl<double>>(p), "SIP", 1e-3);
  }

  // R-SIP: revolute joint + soft link with quadratic curvature (n = 3 + 1)
  {
    RSoftLinkParams<double> p;
    p.ndof = 4;
    p.np = 10;
    p.nu = 1;
    p.dt = 0.01;
    p.mass_density = 1e3;
    p.radius = 0.03;
    p.length = 1.0;
    p.stiffness = 1e6;
    p.damping = 1e4;
    p.g_init = upright_base();
    p.compute_B_soft = [](double x) {
      Eigen::Matrix<double, 6, Eigen::Dynamic> B = Eigen::Matrix<double, 6, Eigen::Dynamic>::Zero(6, 3);
      B(1, 0) = 1.0;
      B(1, 1) = x;
      B(1, 2) = x * x;
      return B;
    };
    p.xi_star_soft << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    p.xi_star_joint.setZero();
    p.B_joint << 0.0, 1.0, 0.0, 0.0, 0.0, 0.0;
    check_model(softrobot::make_shared<ActionModelRSoftLinkTpl<double>>(p), "R-SIP", 1e-3);
  }

  return report("test_action_model_derivatives");
}
