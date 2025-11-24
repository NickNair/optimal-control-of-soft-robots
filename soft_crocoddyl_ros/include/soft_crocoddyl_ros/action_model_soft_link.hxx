#ifndef SOFT_CROCODDYL_ROS_ACTION_MODEL_SOFT_LINK_HXX_
#define SOFT_CROCODDYL_ROS_ACTION_MODEL_SOFT_LINK_HXX_

#include "soft_crocoddyl_ros/action_model_soft_link.hpp"
#include "soft_crocoddyl_ros/utils/gauss_quadrature.hpp"
#include "soft_crocoddyl_ros/utils/magnus.hpp"
#include "soft_crocoddyl_ros/utils/exp_map_T_map_d.hpp"
#include "soft_crocoddyl_ros/utils/dynamics_derivatives.hpp"

namespace crocoddyl
{

  // template <typename Scalar>
  // ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl()
  //     : Base(boost::make_shared<StateVectorTpl<Scalar>>(4), 1, 5),
  //       dt_(Scalar(0.01)), cost_weights_(VectorXs::Ones(5)) {}

  template <typename Scalar>
  ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl()
      : Base(boost::make_shared<StateVectorTpl<Scalar>>(4), 1),
        dt_(0.01),
        ndof_(2),
        nu_dim_(1),
        np_(10),
        mass_density_(1e3),
        radius_(0.03),
        stiffness_(1e6),
        damping_(1e4)
  {
    // Provide default values and state size for 2-DoF model
  }

  template <typename Scalar>
  ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl(const SoftLinkParams<Scalar> &params)
      : Base(boost::make_shared<StateVectorTpl<Scalar>>(2 * params.ndof), params.nu),
        dt_(params.dt),
        ndof_(params.ndof),
        nu_dim_(params.nu),
        nc_(params.np),
        mass_density_(params.mass_density),
        radius_(params.radius),
        stiffness_(params.stiffness),
        damping_(params.damping)
  {
    // Additional setup if needed

    softrobot::gaussQuadrature<Scalar>(nc_, Xs_, Ws_, np_);
    xi_star_ = params.xi_star.template cast<Scalar>();
    g_init_ = params.g_init.template cast<Scalar>();

    double r_2 = radius_ * radius_;
    double r_4 = r_2 * r_2;
    double Jy = (M_PI / 4) * r_4;
    double Jz = Jy;
    double Jx = Jy + Jz;
    double A = M_PI * r_2;

    double v = 0.5;
    double G = stiffness_ / (2 * (1 + v));

    M_bar_ = mass_density_ * (Eigen::Matrix<Scalar, 6, 1>() << Jx, Jy, Jz, A, A, A).finished().asDiagonal();
    G_bar_ << 0, 0, 0, 0, 0, -9.81;

    Eigen::Matrix<Scalar, 6, 6> Sigma = (Eigen::Matrix<Scalar, 6, 1>() << G * Jx, stiffness_ * Jy, stiffness_ * Jz, stiffness_ * A, G * A, G * A).finished().asDiagonal();
    Eigen::Matrix<Scalar, 6, 6> Upsilon = damping_ * (Eigen::Matrix<Scalar, 6, 1>() << Jx, 3 * Jy, 3 * Jz, 3 * A, A, A).finished().asDiagonal();

    // Debug print
    std::cout << "Gauss Quadrature Output:\n";

    std::cout << "Xs = " << Xs_ << std::endl;
    std::cout << "Ws = " << Ws_ << std::endl;
    std::cout << "Sigma = " << Sigma << std::endl;
    // std::cout << "np = " << np_ << std::endl;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_X(6, ndof_);
    B_matrices_.resize(2 * np_ - 1);
    K_ = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    ;
    D_ = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    ;
    for (int i = 1; i < np_; ++i)
    {
      Scalar X = Xs_[i - 1];
      Scalar h = Xs_[i] - Xs_[i - 1];

      Scalar x1 = X + h * (Scalar(0.5) - std::sqrt(Scalar(3.0)) / Scalar(6.0));
      Scalar x2 = X + h * (Scalar(0.5) + std::sqrt(Scalar(3.0)) / Scalar(6.0));
      B_matrices_[i - 1] = params.compute_B(x1);
      B_matrices_[i + np_ - 1] = params.compute_B(x2);
      B_X = params.compute_B(X);
      K_ = K_ + Ws_[i - 1] * B_X.transpose() * Sigma * B_X;
      D_ = D_ + Ws_[i - 1] * B_X.transpose() * Upsilon * B_X;
    }
  }

  template <typename Scalar>
  void ActionModelSoftLinkTpl<Scalar>::calc(
      const boost::shared_ptr<ActionDataAbstract> &data,
      const Eigen::Ref<const VectorXs> &x,
      const Eigen::Ref<const VectorXs> &u)
  {

    Data *d = static_cast<Data *>(data.get());
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q = x.head(ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_dot = x.tail(ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> C = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> G = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(ndof_);

    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> J = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> J_dist = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Jd = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, 1> eta = Eigen::Matrix<Scalar, 6, 1>::Zero();

    Eigen::Matrix<Scalar, 4, 4> g, g_h, g_dist;
    Eigen::Matrix<Scalar, 6, 6> Tg;
    Eigen::Matrix<Scalar, 6, 6> Tgd;
    Eigen::Matrix<Scalar, 6, 1> xi1, xi2, xi1d, xi2d, xi1_dot, xi2_dot;
    Eigen::Matrix<Scalar, 6, 1> omega, omegad;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_h(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term1, term2;

    g = g_init_;

    for (int i = 1; i < np_; ++i)
    {

      Scalar h = Xs_[i] - Xs_[i - 1];
      Scalar X = Xs_[i - 1];
      // std::cout<<X<<"\n";
      // Magnus expansion
      const auto &B_Z1 = B_matrices_[i - 1];
      const auto &B_Z2 = B_matrices_[i + np_ - 1];

      // // Compute strains and strain rates at collocation points

      xi1 = B_Z1 * q + xi_star_;
      xi2 = B_Z2 * q + xi_star_;
      xi1d = B_Z1 * q_dot;
      xi2d = B_Z2 * q_dot;

      softrobot::Magnus(h, B_Z1, B_Z2, xi1, xi2, xi1d, xi2d, omega, omegad, Z_h); // Assume function fills the outputs

      // Exponential and tangent maps

      softrobot::exp_map_T_map_d(omega, omegad, g_h, Tg, Tgd); // Assume function fills the outputs

      // std::cout<<g_h<<"\n";
      // Update strain Jacobian
      J = softrobot::Adj(softrobot::ginv(g_h)) * (J + Tg * Z_h);

      // // Jd update
      xi1_dot = B_Z1 * q_dot;
      xi2_dot = B_Z2 * q_dot;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term1 = (softrobot::adj_xi(eta) * Tg + Tgd) * Z_h;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term2 = Tg * ((std::sqrt(3.) * h * h / 6.) * (softrobot::adj_xi(xi1_dot) * B_Z2 - softrobot::adj_xi(xi2_dot) * B_Z1));
      Jd = softrobot::Adj(softrobot::ginv(g_h)) * (Jd + term1 + term2);

      // State update
      g = g * g_h;
      eta = softrobot::Adj(softrobot::ginv(g_h)) * (eta + Tg * omegad);

      // // Dynamics
      M += Ws_[i] * J.transpose() * M_bar_ * J;
      C += Ws_[i] * J.transpose() * (softrobot::adjCo(eta) * M_bar_ * J + M_bar_ * Jd);
      G += Ws_[i] * J.transpose() * M_bar_ * softrobot::Adj(softrobot::ginv(g)) * G_bar_;

      // if(i==5)
      // {
      //   J_dist = J;
      //   g_dist = g;
      // }

      if (disturb_gp_ >= 0 && disturb_gp_ < np_ && i == disturb_gp_)
      {
        J_dist = J;
        g_dist = g;
      }
    }

    g.template block<3, 1>(0, 3).setZero(); // g(1:3,4) = zeros(3,1);
    
    // Compute F = J^T * coAdj(ginv(g)) * [0; u ; 0 ; 0 ; 0 ; 0]
    Eigen::Matrix<Scalar, 6, 1> wrench = Eigen::Matrix<Scalar, 6, 1>::Zero();
    Eigen::Matrix<Scalar, 6, 1> dist_wrench = Eigen::Matrix<Scalar, 6, 1>::Zero();
    // std::cout<<u;
    wrench(1) = u[0];
    // wrench(2) = u[1];
    // dist_wrench[3] = x.norm() < 1e-3 ? -1.5 : 0; // second component corresponds to y-direction force
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> F = J.transpose() * softrobot::coAdj(softrobot::ginv(g)) * wrench;
    // J_dist.transpose() * softrobot::coAdj(softrobot::ginv(g_dist)) * dist_wrench;

    // -------- external disturbance wrench (Gauss-point) --------
    if (disturb_scale_ != Scalar(0) && disturb_gp_ >= 0 && disturb_gp_ < np_)
    {
      // Map the 6D wrench at the chosen GP to generalized forces
      // NOTE: if disturb_wrench_ is expressed in the local GP frame, Ad_{g_dist}^{-T} handles frame change.
      // If your wrench is already in the same frame as J_dist, you can drop the coAdj(...).
      g_dist.template block<3, 1>(0, 3).setZero();
      Eigen::Matrix<Scalar, 6, 1> w_ext = disturb_scale_ * disturb_wrench_;
      F.noalias() += J_dist.transpose() * softrobot::coAdj(softrobot::ginv(g_dist)) * w_ext;
    }

    // Compute q_ddot using inverse or pseudoinverse of M_
    VectorXs rhs = -C * q_dot - K_ * q - D_ * q_dot + G + F;
    VectorXs q_ddot(ndof_);

    if (!M.array().isNaN().any())
    {
      Eigen::FullPivLU<Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>> lu(M);
      if (lu.rank() == ndof_)
      {
        q_ddot = M.ldlt().solve(rhs); // Efficient for positive-definite M_
      }
      else
      {
        q_ddot = M.completeOrthogonalDecomposition().solve(rhs); // Pseudo-inverse fallback
      }
    }
    else
    {
      std::cerr << "NaN in Mass Matrix" << std::endl;
      q_ddot = VectorXs::Constant(ndof_, std::numeric_limits<Scalar>::infinity());
    }

    // Final state derivative: x_dot = [q_dot; q_ddot]
    VectorXs x_dot(2 * ndof_);
    x_dot.head(ndof_) = q_dot;
    x_dot.tail(ndof_) = q_ddot;

    // // Validate input
    // assert(x.size() == 2 * ndof_ && "State vector x has wrong dimension");
    // assert(u.size() == 1 && "Control vector u should be scalar");

    // // === Dynamics ===
    // VectorXs x_dot = VectorXs::Ones(2 * ndof_);
    VectorXs xnext = x + dt_ * x_dot; // simple Euler integration
    d->xnext = xnext;
    const std::size_t nu = u.size(); // control dimension
    const std::size_t nx = x.size();

    VectorXs r(2 * ndof_ + nu);
    for (std::size_t i = 0; i < 2 * ndof_; ++i)
    {
      r[i] = cost_weights_[i] * (x[i]);
    };

    for (std::size_t i = 0; i < nu; ++i)
    {
      r[2 * ndof_ + i] = cost_weights_[2 * ndof_ + i] * u[i];
    }
    // std::cout<<r<<"\n";
    // Compute norm of q = x.head(ndof)
    // Scalar q_norm = x.head(ndof_).norm();
    // Scalar scaling = (q_norm > Scalar(1)) ? (Scalar(1.0) / q_norm) : Scalar(1.0);

    d->cost = Scalar(0.5) * r.dot(r);
  }

  template <typename Scalar>
  void ActionModelSoftLinkTpl<Scalar>::calcDiff(
      const boost::shared_ptr<ActionDataAbstract> &data,
      const Eigen::Ref<const VectorXs> &x,
      const Eigen::Ref<const VectorXs> &u)
  {

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q = x.head(ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qd = x.tail(ndof_);
    calc(data, x, u); // populates d->xnext

    Data *d = static_cast<Data *>(data.get());
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> x_dot_ = (d->xnext - x) / dt_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qdd = x_dot_.tail(ndof_);

    // Forward Pass Initialization
    const int ndof = ndof_;
    const int np = np_; // number of collocation points
    const Scalar h_sqrt3 = std::sqrt(3.0);
    const int dof6 = 6;

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof, ndof);

    // Preallocate large matrices
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> S = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(dof6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Sd = S;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> J = S;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Jd = S;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> eta = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(dof6 * np);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> etad = eta;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> g = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(4 * np, 4);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Adg_hinv = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(dof6 * np, dof6);

    // Extra terms
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> omega = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, np);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Z = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(dof6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> T = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(dof6 * np, dof6);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> f = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(4, np);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> fd = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(4, np);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> adjOmegap = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(24 * np, 6);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> R = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Q = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Y = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> R_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> L_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Q_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Y_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * np, ndof);

    // g initial
    g.block(0, 0, 4, 4) = g_init_;

    // Forward pass loop
    for (int i = 0; i < np - 1; ++i)
    {
      Scalar h = Xs_[i + 1] - Xs_[i];
      Scalar X = Xs_[i];

      // Scalar x1 = X + h * (Scalar(0.5) - h_sqrt3 / Scalar(6.0));
      // Scalar x2 = X + h * (Scalar(0.5) + h_sqrt3 / Scalar(6.0));

      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_Z1 = B_matrices_[i];
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_Z2 = B_matrices_[i + np];

      // Define containers for output of compute_forward_pass_terms
      Eigen::Matrix<Scalar, 6, 1> omega_i;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_i(6, ndof);
      Eigen::Matrix<Scalar, 4, 4> g_h;
      Eigen::Matrix<Scalar, 6, 6> T_i;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> S_here(6, ndof);
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Sd_here(6, ndof);
      Eigen::Matrix<Scalar, 4, 1> f_i;
      Eigen::Matrix<Scalar, 4, 1> fd_i;
      Eigen::Matrix<Scalar, 24, 6> adj_omegap_i;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSdq_qd(6, ndof);
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSdq_qdd(6, ndof);
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSddq_qd(6, ndof);

      // Call the function
      softrobot::compute_forward_pass_terms(
          h, B_Z1, B_Z2, q, qd, qdd, xi_star_,
          omega_i, Z_i, g_h, T_i, S_here, Sd_here,
          f_i, fd_i, adj_omegap_i,
          dSdq_qd, dSdq_qdd, dSddq_qd);

      // Store results into larger matrices
      omega.col(i) = omega_i;
      Z.block(6 * i, 0, 6, ndof) = Z_i;
      T.block(6 * i, 0, 6, 6) = T_i;
      f.col(i) = f_i;
      fd.col(i) = fd_i;
      adjOmegap.block(24 * i, 0, 24, 6) = adj_omegap_i;
      // Extract current segment blocks

      auto g_here = g.block(4 * i, 0, 4, 4);
      auto eta_here = eta.block(6 * i, 0, 6, 1);
      auto etad_here = etad.block(6 * i, 0, 6, 1);
      auto J_here = J.block(6 * i, 0, 6, J.cols());
      auto Jd_here = Jd.block(6 * i, 0, 6, Jd.cols());
      // Convert to full matrices
      Eigen::Matrix<Scalar, 6, 1> eta_here_mat = eta_here;
      Eigen::Matrix<Scalar, 6, 1> etad_here_mat = etad_here;
      Eigen::Matrix<Scalar, 4, 4> g_here_mat = g_here;

      auto Adg_hinv_here = softrobot::Adj(softrobot::ginv(g_h));

      // Compute intermediate quantities
      Eigen::Matrix<Scalar, 6, 1> eta_p = eta_here_mat + S_here * qd;
      Eigen::Matrix<Scalar, 6, 1> etad_p = etad_here_mat + S_here * qdd +
                                           softrobot::adj_xi(eta_here_mat) * S_here * qd + Sd_here * qd;

      auto R_here = softrobot::adj_xi(eta_p) * S_here + dSdq_qd;
      auto L_here = softrobot::adj_xi(etad_p) * S_here +
                    softrobot::adj_xi(eta_p) * R_here +
                    softrobot::adj_xi(eta_here_mat) * dSdq_qd +
                    dSddq_qd + dSdq_qdd;

      Eigen::Matrix<Scalar, 6, 1> temp_vec = softrobot::Adj(softrobot::ginv(g_here_mat)) * G_bar_;
      auto Q_here = L_here - softrobot::adj_xi(temp_vec) * S_here;

      auto Y_here = R_here + Sd_here + softrobot::adj_xi(eta_here_mat) * S_here;

      // Update for segment i+1
      g.block(4 * (i + 1), 0, 4, 4) = g_here * g_h;

      J.block(6 * (i + 1), 0, 6, J.cols()) = Adg_hinv_here * (J_here + S_here);

      Jd.block(6 * (i + 1), 0, 6, Jd.cols()) = Adg_hinv_here * (Jd_here + Sd_here + softrobot::adj_xi(eta_here_mat) * S_here);

      eta.block(6 * (i + 1), 0, 6, 1) = Adg_hinv_here * eta_p;
      etad.block(6 * (i + 1), 0, 6, 1) = Adg_hinv_here * etad_p;

      S.block(6 * i, 0, 6, S.cols()) = S_here;
      Sd.block(6 * i, 0, 6, Sd.cols()) = Sd_here;

      R.block(6 * i, 0, 6, R.cols()) = R_here;
      Q.block(6 * i, 0, 6, Q.cols()) = Q_here;
      Y.block(6 * i, 0, 6, Y.cols()) = Y_here;

      R_B.block(6 * (i + 1), 0, 6, R_B.cols()) = Adg_hinv_here * (R_B.block(6 * i, 0, 6, R_B.cols()) + R_here);

      L_B.block(6 * (i + 1), 0, 6, L_B.cols()) = Adg_hinv_here * (L_B.block(6 * i, 0, 6, L_B.cols()) + L_here);

      Q_B.block(6 * (i + 1), 0, 6, Q_B.cols()) = Adg_hinv_here * (Q_B.block(6 * i, 0, 6, Q_B.cols()) + Q_here);

      Y_B.block(6 * (i + 1), 0, 6, Y_B.cols()) =
          R_B.block(6 * (i + 1), 0, 6, R_B.cols()) +
          Jd.block(6 * (i + 1), 0, 6, Jd.cols());

      Adg_hinv.block(6 * i, 0, 6, Adg_hinv.cols()) = Adg_hinv_here;

      M += Ws_[i + 1] *
           J.block(6 * (i + 1), 0, 6, J.cols()).transpose() *
           M_bar_ *
           J.block(6 * (i + 1), 0, 6, J.cols());
    }
    // Get tip transform and Jacobian
    Eigen::Matrix<Scalar, 4, 4> g_tip = g.block(4 * (np - 1), 0, 4, 4);
    g_tip.template block<3, 1>(0, 3).setZero(); // zero out translation
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> J_tip = J.block(6 * (np - 1), 0, 6, ndof);
    // Eigen::Matrix<Scalar, 6, 6> F_local = softrobot::coAdj(softrobot::ginv(g_tip));

    // Init
    Eigen::Matrix<Scalar, -1, 1> ID = Eigen::Matrix<Scalar, -1, 1>::Zero(ndof);
    Eigen::Matrix<Scalar, -1, -1> dID_dq = Eigen::Matrix<Scalar, -1, -1>::Zero(ndof, ndof);
    Eigen::Matrix<Scalar, -1, -1> dID_dqd = Eigen::Matrix<Scalar, -1, -1>::Zero(ndof, ndof);

    Eigen::Matrix<Scalar, 6, 6> M_C = Eigen::Matrix<Scalar, 6, 6>::Zero();
    Eigen::Matrix<Scalar, 6, 6> N_C = Eigen::Matrix<Scalar, 6, 6>::Zero();
    Eigen::Matrix<Scalar, 6, 1> F_C = Eigen::Matrix<Scalar, 6, 1>::Zero();
    Eigen::Matrix<Scalar, 6, 1> F_ext_C = Eigen::Matrix<Scalar, 6, 1>::Zero();
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> P_S(6, ndof), U_S(6, ndof), V_S(6, ndof), W_S(6, ndof);
    P_S.setZero();
    U_S.setZero();
    V_S.setZero();
    W_S.setZero();

    for (int i = np - 2; i >= 0; --i)
    {
      Scalar h = Xs_[i + 1] - Xs_[i];
      Scalar X = Xs_[i];

      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_Z1 = B_matrices_[i];
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_Z2 = B_matrices_[i + np];

      auto coAdg_hinv_here = Adg_hinv.block(6 * i, 0, 6, 6).transpose();
      auto Adg_hinv_here = coAdg_hinv_here.transpose();

      Eigen::Matrix<Scalar, 4, 4> g_here = g.block(4 * (i + 1), 0, 4, 4);
      Eigen::Matrix<Scalar, 6, 1> eta_here = eta.block(6 * (i + 1), 0, 6, 1);
      auto etad_here = etad.block(6 * (i + 1), 0, 6, 1);

      auto J_here = J.block(6 * i, 0, 6, ndof);
      auto S_here = S.block(6 * i, 0, 6, ndof);

      Eigen::Matrix<Scalar, 6, 1> omega_here = omega.col(i);
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Z_here = Z.block(6 * i, 0, 6, ndof);
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> T_here = T.block(6 * i, 0, 6, 6);
      Eigen::Matrix<Scalar, 4, 1> f_here = f.col(i);
      Eigen::Matrix<Scalar, 4, 1> fd_here = fd.col(i);
      Eigen::Matrix<Scalar, 24, 6> adjOmegap_here = adjOmegap.block(24 * i, 0, 24, 6);

      auto R_here = R.block(6 * i, 0, 6, ndof);
      auto Q_here = Q.block(6 * i, 0, 6, ndof);
      auto Y_here = Y.block(6 * i, 0, 6, ndof);

      auto R_B_here = R_B.block(6 * i, 0, 6, ndof);
      auto Q_B_here = Q_B.block(6 * i, 0, 6, ndof);
      auto Y_B_here = Y_B.block(6 * i, 0, 6, ndof);

      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M_i = Ws_(i + 1) * M_bar_;
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> F_i = -M_i * softrobot::Adj(softrobot::ginv(g_here)) * G_bar_;

      Eigen::Matrix<Scalar, 6, 1> temp_vec = M_i * eta_here;
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> N_i = softrobot::coadjbar(temp_vec) + softrobot::adjCo(eta_here) * M_i - M_i * softrobot::adj_xi(eta_here);

      if (i == np - 2)
      {
        Eigen::Matrix<Scalar, 6, 1> uvec = Eigen::Matrix<Scalar, 6, 1>::Zero();
        uvec(1) = u[0]; // [0; u; 0; 0; 0; 0]
        // uvec(2) = u[1];
        auto temp = softrobot::coAdj(g_tip);
        Eigen::Matrix<Scalar, 6, 1> F_local = temp.transpose() * uvec;
        F_i += M_i * etad_here + softrobot::adjCo(eta_here) * M_i * eta_here - F_local;
      }
      else
      {
        F_i += M_i * etad_here + softrobot::adjCo(eta_here) * M_i * eta_here;
      }

      M_C = coAdg_hinv_here * (M_i + M_C) * Adg_hinv_here;
      N_C = coAdg_hinv_here * (N_i + N_C) * Adg_hinv_here;
      F_C = coAdg_hinv_here * (F_i + F_C);

      // Intermediate terms
      P_S = coAdg_hinv_here * P_S;
      U_S = coAdg_hinv_here * U_S;
      V_S = coAdg_hinv_here * V_S;
      W_S = coAdg_hinv_here * W_S;

      P_S += softrobot::coadjbar(F_C) * S_here;

      U_S += N_C * R_here + M_C * Q_here;
      V_S += N_C * S_here + M_C * Y_here;

      // Call user-defined dynamics derivative term computation
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dSTdq_FC = softrobot::compute_dSTdqFC(h, omega_here, B_Z1, B_Z2,
                                                                                                  Z_here, T_here, f_here, fd_here,
                                                                                                  adjOmegap_here, F_C);

      ID += S_here.transpose() * F_C;

      dID_dq += dSTdq_FC + S_here.transpose() * (N_C * R_B_here + M_C * Q_B_here + U_S + P_S);

      dID_dqd += S_here.transpose() * (N_C * J_here + M_C * Y_B_here + V_S);
    }

    Eigen::Matrix<Scalar, 6, 1> uvec = Eigen::Matrix<Scalar, 6, 1>::Zero();
    uvec(1) = u[0]; // [0; u; 0; 0; 0; 0]
    // uvec(2) = u[1];
    auto temp = softrobot::coAdj(g_tip);
    Eigen::Matrix<Scalar, 6, 1> F_local = temp.transpose() * uvec;
    Eigen::Matrix<Scalar, 6, 6> eye_theta = Eigen::Matrix<Scalar, 6, 6>::Zero();
    eye_theta(0, 0) = 1.0;
    eye_theta(1, 1) = 1.0;
    eye_theta(2, 2) = 1.0;
    F_ext_C = (-softrobot::coadjbar(F_local) * eye_theta * J_tip);

    // std::cout<<"Debug"<<F_local<<"\n";
    // dID_dq+=J_tip.transpose() *F_ext_C;
    // std::cout<<"Debug"<<dID_dq<<"\n";
    // Compute final derivatives

    Eigen::Matrix<Scalar, -1, -1> dFD_dq = M.ldlt().solve(-K_ - dID_dq);
    Eigen::Matrix<Scalar, -1, -1> dFD_dqd = M.ldlt().solve(-D_ - dID_dqd);

    Eigen::Matrix<Scalar, 6, 1> E = Eigen::Matrix<Scalar, 6, 1>::Zero();
    E(1) = 1.0;
    // E(2, 1) = 1.0;
    Eigen::Matrix<Scalar, -1, -1> dFD_du = M.ldlt().solve(J_tip.transpose() * softrobot::coAdj(softrobot::ginv(g_tip)) * E);

    // Set identity part of Fx
    data->Fx.setIdentity(2 * ndof_, 2 * ndof_);

    // Fill in the dt-scaled dynamics derivatives
    data->Fx.block(0, ndof_, ndof_, ndof_) = dt_ * Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Identity(ndof_, ndof_);
    data->Fx.block(ndof_, 0, ndof_, ndof_) += dt_ * dFD_dq;      // ∂f/∂q
    data->Fx.block(ndof_, ndof_, ndof_, ndof_) += dt_ * dFD_dqd; // ∂f/∂v

    // Fu = [0; dt * dFD_du]
    data->Fu.setZero(2 * ndof_, nu_);
    data->Fu.block(ndof_, 0, ndof_, nu_) = dt_ * dFD_du;

    // Gradients
    for (std::size_t i = 0; i < 2 * ndof_; ++i)
    {
      data->Lx[i] = cost_weights_[i] * cost_weights_[i] * x[i];
    }
    for (std::size_t i = 0; i < nu_; ++i)
    {
      data->Lu[i] = cost_weights_[2 * ndof_ + i] * cost_weights_[2 * ndof_ + i] * u[i];
    }

    // Hessians
    data->Lxx.setZero();
    for (std::size_t i = 0; i < 2 * ndof_; ++i)
    {
      data->Lxx(i, i) = cost_weights_[i] * cost_weights_[i];
    }

    data->Luu.setZero();
    for (std::size_t i = 0; i < nu_; ++i)
    {
      data->Luu(i, i) = cost_weights_[2 * ndof_ + i] * cost_weights_[2 * ndof_ + i];
    }
  }

  template <typename Scalar>
  boost::shared_ptr<typename ActionModelSoftLinkTpl<Scalar>::ActionDataAbstract>
  ActionModelSoftLinkTpl<Scalar>::createData()
  {
    return boost::make_shared<Data>(this);
  }

  template <typename Scalar>
  bool ActionModelSoftLinkTpl<Scalar>::checkData(
      const boost::shared_ptr<ActionDataAbstract> &data)
  {
    return static_cast<bool>(boost::dynamic_pointer_cast<Data>(data));
  }

  template <typename Scalar>
  typename ActionModelSoftLinkTpl<Scalar>::Scalar
  ActionModelSoftLinkTpl<Scalar>::get_dt() const
  {
    return dt_;
  }

  template <typename Scalar>
  void ActionModelSoftLinkTpl<Scalar>::set_dt(const Scalar dt)
  {
    dt_ = dt;
  }

  template <typename Scalar>
  template <typename NewScalar>
  ActionModelSoftLinkTpl<NewScalar>
  ActionModelSoftLinkTpl<Scalar>::cast() const
  {
    return ActionModelSoftLinkTpl<NewScalar>();
  }

  template <typename Scalar>
  void ActionModelSoftLinkTpl<Scalar>::print(std::ostream &os) const
  {
    os << "ActionModelSoftLink {dt=" << dt_ << "}";
  }

} // namespace crocoddyl

#endif // SOFTROBOT_ACTION_MODEL_SOFT_LINK_HXX_
