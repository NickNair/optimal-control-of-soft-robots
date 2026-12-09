#ifndef SOFTROBOT_ACTION_MODEL_RSOFT_LINK_HXX_
#define SOFTROBOT_ACTION_MODEL_RSOFT_LINK_HXX_

#include "softrobot/action_model_r_soft_link.hpp"
#include "softrobot/utils/gauss_quadrature.hpp"
#include "softrobot/utils/magnus.hpp"
#include "softrobot/utils/exp_map_T_map_d.hpp"
#include "softrobot/utils/dynamics_derivatives.hpp"

namespace crocoddyl
{

  // template <typename Scalar>
  // ActionModelRRSoftLinkTpl<Scalar>::ActionModelRRSoftLinkTpl()
  //     : Base(softrobot::make_shared<StateVectorTpl<Scalar>>(4), 1, 5),
  //       dt_(Scalar(0.01)), cost_weights_(VectorXs::Ones(5)) {}

  template <typename Scalar>
  ActionModelRSoftLinkTpl<Scalar>::ActionModelRSoftLinkTpl()
      : Base(softrobot::make_shared<StateVectorTpl<Scalar>>(4), 1),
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
  ActionModelRSoftLinkTpl<Scalar>::ActionModelRSoftLinkTpl(const RSoftLinkParams<Scalar> &params)
      : Base(softrobot::make_shared<StateVectorTpl<Scalar>>(2 * params.ndof), params.nu),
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

    L_      = params.length;
    softrobot::gaussQuadrature<Scalar>(nc_, Xs_, Ws_, np_);
    cost_weights_ = VectorXs::Ones(2 * ndof_ + nu_dim_);  // overwritten by set_cost_weights()
    x_goal_ = VectorXs::Zero(2 * ndof_);                  // upright equilibrium; see set_x_goal()
    xi_star_joint_ = params.xi_star_joint.template cast<Scalar>();
    xi_star_soft_ = params.xi_star_soft.template cast<Scalar>();
    B_joint_ = params.B_joint.template cast<Scalar>();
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
    // std::cout << "Gauss Quadrature Output:\n";

    // std::cout << "Xs = " << Xs_ << std::endl;
    // std::cout << "Ws = " << Ws_ << std::endl;
    // std::cout << "Sigma = " << Sigma << std::endl;
    // std::cout << "np = " << np_ << std::endl;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_X(6, ndof_ - 1);
    B_matrices_.resize(2 * np_ - 1);
    K_ = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    ;
    K_(0,0) = params.joint_stiffness;
    D_ = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    D_(0,0) = params.joint_damping;

    

      
   
    for (int i = 1; i < np_; ++i)
    {
      Scalar X = Xs_[i - 1];
      Scalar h = (Xs_[i] - Xs_[i - 1])*L_;

      Scalar x1 = (X + (h/L_) * (Scalar(0.5) - std::sqrt(Scalar(3.0)) / Scalar(6.0)));
      Scalar x2 = (X + (h/L_) * (Scalar(0.5) + std::sqrt(Scalar(3.0)) / Scalar(6.0)));

      Eigen::Matrix<Scalar, 6, 1> Bdof_;
      Eigen::Matrix<Scalar  , 6, 1> Bodr_;
      Bdof_ << 0, 1, 0, 0, 0, 0;  // Enable first 3 modes
      Bodr_ << 0, 2, 0, 0, 0, 0;  // Polynomial orders
      // softrobot::B_LegendrePolynomial(x1, Bdof_, Bodr_);

      // B_matrices_[i - 1] =   (1/L_) * params.compute_B_soft(x1);
      // B_matrices_[i + np_ - 1] =  (1/L_) *  params.compute_B_soft(x2);
      // B_X =  (1/L_) * params.compute_B_soft(X);

      B_matrices_[i - 1] =   (1/L_) * softrobot::B_LegendrePolynomial(x1, Bdof_, Bodr_); 
      B_matrices_[i + np_ - 1] =   (1/L_) *  softrobot::B_LegendrePolynomial(x2, Bdof_, Bodr_);
      B_X =  (1/L_) * softrobot::B_LegendrePolynomial(X, Bdof_, Bodr_);

      K_.block(1, 1, ndof_ - 1, ndof_ - 1) = K_.block(1, 1, ndof_ - 1, ndof_ - 1) + Ws_[i - 1] * B_X.transpose() * Sigma * B_X ;
      D_.block(1, 1, ndof_ - 1, ndof_ - 1) = D_.block(1, 1, ndof_ - 1, ndof_ - 1) + Ws_[i - 1] * B_X.transpose() * Upsilon * B_X ;

      
    }
  }


  template <typename Scalar>
  void ActionModelRSoftLinkTpl<Scalar>::calc(
      const softrobot::shared_ptr<ActionDataAbstract> &data,
      const Eigen::Ref<const VectorXs> &x,
      const Eigen::Ref<const VectorXs> &u)
  {

    Data *d = static_cast<Data *>(data.get());
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q = x.head(ndof_);
    // std::cout<<q<<"\n";
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_dot = x.tail(ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_joint = q.head(1);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_dot_joint = q_dot.head(1);

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_soft = q.tail(ndof_ - 1);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_dot_soft = q_dot.tail(ndof_ - 1);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> C = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> G = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(ndof_);

    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> J = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> J_dist = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);

    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Jf = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Jd = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, 1> eta = Eigen::Matrix<Scalar, 6, 1>::Zero();

    Eigen::Matrix<Scalar, 4, 4> g, g_h, gf, g_dist;
    Eigen::Matrix<Scalar, 6, 6> Tg;
    Eigen::Matrix<Scalar, 6, 6> Tgd;
    Eigen::Matrix<Scalar, 6, 1> xi1, xi2, xi1d, xi2d, xi1_dot, xi2_dot;
    g = g_init_;

    xi1 = B_joint_ * q_joint + xi_star_joint_;
    xi1d = B_joint_ * q_dot_joint;
    softrobot::exp_map_T_map_d(xi1, xi1d, g_h, Tg, Tgd);
    g = g * g_h;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> temp = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6, ndof_);

    temp.col(0) = Tg * B_joint_;
    J = softrobot::Adj(softrobot::ginv(g_h)) * (J + temp);
    temp.setZero();
    temp.col(0) = (softrobot::adj_xi(eta) * Tg + Tgd) * B_joint_;

    Jd = softrobot::Adj(softrobot::ginv(g_h)) * (Jd + temp);
    eta = softrobot::Adj(softrobot::ginv(g_h)) * (eta + Tg * xi1d);

    Jf = J;
    gf = g;
    Eigen::Matrix<Scalar, 6, 1> omega, omegad;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_h(6, ndof_ - 1);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term1, term2;

    for (int i = 1; i < np_; ++i)
    {

      Scalar h = (Xs_[i] - Xs_[i - 1])*L_;
      Scalar X = Xs_[i - 1];
      // std::cout<<X<<"\n";
      // Magnus expansion
      const auto &B_Z1 = B_matrices_[i - 1];
      const auto &B_Z2 = B_matrices_[i + np_ - 1];

      // // Compute strains and strain rates at collocation points

      xi1 = B_Z1 * q_soft + xi_star_soft_;
      xi2 = B_Z2 * q_soft + xi_star_soft_;
      xi1d = B_Z1 * q_dot_soft;
      xi2d = B_Z2 * q_dot_soft;

      softrobot::Magnus(h, B_Z1, B_Z2, xi1, xi2, xi1d, xi2d, omega, omegad, Z_h); // Assume function fills the outputs

      // Exponential and tangent maps

      softrobot::exp_map_T_map_d(omega, omegad, g_h, Tg, Tgd); // Assume function fills the outputs

      // std::cout<<g_h<<"\n";
      // Update strain Jacobian
      temp.setZero();
      temp.block(0, 1, 6, ndof_ - 1) = Tg * Z_h;
      J = softrobot::Adj(softrobot::ginv(g_h)) * (J + temp);

      temp.setZero();

      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term1 = (softrobot::adj_xi(eta) * Tg + Tgd) * Z_h;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term2 = Tg * ((std::sqrt(3.) * h * h / 6.) * (softrobot::adj_xi(xi1d) * B_Z2 - softrobot::adj_xi(xi2d) * B_Z1));

      temp.block(0, 1, 6, ndof_ - 1) = term1 + term2;
      Jd = softrobot::Adj(softrobot::ginv(g_h)) * (Jd + temp);

      // std::cout<<"J"<<J<<"\n";
      // std::cout<<"Jd"<<Jd<<"\n";

      g = g * g_h;

      eta = softrobot::Adj(softrobot::ginv(g_h)) * (eta + Tg * omegad);

      if (disturb_gp_ >= 0 && disturb_gp_ < np_ && i == disturb_gp_)
      {
        J_dist = J;
        g_dist = g;
      }

      // // Dynamics

      M += Ws_[i] * J.transpose() * M_bar_ * J;
      C += Ws_[i] * J.transpose() * (softrobot::adjCo(eta) * M_bar_ * J + M_bar_ * Jd);
      G += Ws_[i] * J.transpose() * M_bar_ * softrobot::Adj(softrobot::ginv(g)) * G_bar_;
    }
    gf.template block<3, 1>(0, 3).setZero(); // g(1:3,4) = zeros(3,1);
    Eigen::Matrix<Scalar, 6, 1> wrench = Eigen::Matrix<Scalar, 6, 1>::Zero();
    wrench(1) = u[0];
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> F = Jf.transpose() * softrobot::coAdj(softrobot::ginv(gf)) * wrench;


    Eigen::Matrix<Scalar, 6, 1> dist_wrench = Eigen::Matrix<Scalar, 6, 1>::Zero();
   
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

    // std::cout<<M<<"\n";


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
    // VectorXs x_dot(2 * ndof_);
    // x_dot.head(ndof_) = q_dot;
    // x_dot.tail(ndof_) = q_ddot;

    // VectorXs xnext = x + dt_ * x_dot; // simple Euler integration
    // d->xnext = xnext;


    // --- Symplectic Euler integration ---

    // Update velocities first using acceleration
    q_dot += dt_ * q_ddot;

    // Update positions using the updated velocity
    q     += dt_ * q_dot;

    // Pack back into the state vector
    VectorXs xnext(2 * ndof_);
    xnext.head(ndof_) = q;
    xnext.tail(ndof_) = q_dot;

    d->xnext = xnext;


    const std::size_t nu = u.size(); // control dimension
    const std::size_t nx = x.size();

    VectorXs r(2 * ndof_ + nu);
    for (std::size_t i = 0; i < 2 * ndof_; ++i)
    {
      r[i] = cost_weights_[i] * (x[i] - x_goal_[i]);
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
  void ActionModelRSoftLinkTpl<Scalar>::calcDiff(
      const softrobot::shared_ptr<ActionDataAbstract> &data,
      const Eigen::Ref<const VectorXs> &x,
      const Eigen::Ref<const VectorXs> &u)
  {

    int nj = np_;
    int nc = np_ + 1;
    int ic = 1;
    int ij = 1;


    // Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> omega = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, nj);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Z = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Adg_hinv = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, 6);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> T = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, 6);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> S = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Sd = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dSdq_qd = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dSdq_qdd = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dSddq_qd = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> R = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> L = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Q = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Y = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nj, ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> f = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(4, nj);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> fd = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(4, nj);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> adjOmegap = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(24 * nj, 6);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> g = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(4 * nc, 4);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> J = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nc, ndof_);
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Jf = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Jd = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nc, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> eta = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(6 * nc);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> etad = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(6 * nc);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> R_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nc, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> L_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nc, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Q_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nc, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Y_B = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(6 * nc, ndof_);

    g.block(0, 0, 4, 4) = g_init_;

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q = x.head(ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qd = x.tail(ndof_);
    calc(data, x, u); // populates d->xnext

    Data *d = static_cast<Data *>(data.get());
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> x_dot_ = (d->xnext - x) / dt_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qdd = x_dot_.tail(ndof_);

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qr = q.head(1);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qs = q.tail(ndof_ - 1);

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qrd = qd.head(1);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qsd = qd.tail(ndof_ - 1);

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qrdd = qdd.head(1);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> qsdd = qdd.tail(ndof_ - 1);

    Eigen::Matrix<Scalar, 4, 4> g_here = g.block(0, 0, 4, 4);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> J_here = J.block(0, 0, 6, J.cols());
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Jd_here = Jd.block(0, 0, 6, Jd.cols());
    Eigen::Matrix<Scalar, 6, 1> eta_here = eta.block(0, 0, 6, 1);
    Eigen::Matrix<Scalar, 6, 1> etad_here = etad.block(0, 0, 6, 1);

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> R_Bhere = R_B.block(0, 0, 6, R_B.cols());
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> L_Bhere = L_B.block(0, 0, 6, R_B.cols());
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Q_Bhere = Q_B.block(0, 0, 6, R_B.cols());
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Y_Bhere = Y_B.block(0, 0, 6, R_B.cols());

    Eigen::Matrix<Scalar, 6, 1> omega_tmp;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_tmp(6, 1);
    Eigen::Matrix<Scalar, 4, 4> g_h, gf;
    Eigen::Matrix<Scalar, 6, 6> T_tmp;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> S_tmp(6, 1);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Sd_tmp(6, 1);
    Eigen::Matrix<Scalar, 4, 1> f_tmp;
    Eigen::Matrix<Scalar, 4, 1> fd_tmp;
    Eigen::Matrix<Scalar, 24, 6> adjOmegap_tmp;
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSdq_qd_tmp(6, 1);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSdq_qdd_tmp(6, 1);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSddq_qd_tmp(6, 1);


    // ---- Call function ----
    softrobot::compute_forward_pass_terms_rigid(
        B_joint_, qr, qrd, qrdd, xi_star_joint_,
        omega_tmp, Z_tmp, g_h, T_tmp, S_tmp, Sd_tmp,
        f_tmp, fd_tmp, adjOmegap_tmp,
        dSdq_qd_tmp, dSdq_qdd_tmp, dSddq_qd_tmp);

    
    

        // std::cout<<"first"<<g_h<<"\n";

    auto Adg_hinv_here = softrobot::Adj(softrobot::ginv(g_h));

    omega.block(0, 0, 6, 1) = omega_tmp;
    Z.block(0, 0, 6, 1) = Z_tmp.col(0);
    T.block(0, 0, 6, T_tmp.cols()) = T_tmp.topRows(6);
    S.block(0, 0, 6, 1) = S_tmp.col(0);
    Sd.block(0, 0, 6, 1) = Sd_tmp.col(0);
    f.block(0, 0, 4, 1) = f_tmp;
    fd.block(0, 0, 4, 1) = fd_tmp;
    adjOmegap.block(0, 0, 24, 6) = adjOmegap_tmp.block(0, 0, 24, 6);
    dSdq_qd.block(0, 0, 6, 1) = dSdq_qd_tmp.col(0);
    dSdq_qdd.block(0, 0, 6, 1) = dSdq_qdd_tmp.col(0);
    dSddq_qd.block(0, 0, 6, 1) = dSddq_qd_tmp.col(0);

    Eigen::Matrix<Scalar, 6, 1> eta_p = eta_here + S_tmp * qrd;
    Eigen::Matrix<Scalar, 6, 1> etad_p = etad_here + S_tmp * qrdd +
                                         softrobot::adj_xi(eta_here) * S_tmp * qrd + Sd_tmp * qrd;

    R.block(0, 0, 6, 1) = softrobot::adj_xi(eta_p) * S_tmp + dSdq_qd_tmp;

    L.block(0, 0, 6, 1) = softrobot::adj_xi(etad_p) * S_tmp + softrobot::adj_xi(eta_p) * R.block(0, 0, 6, 1) + softrobot::adj_xi(eta_here) * dSdq_qd_tmp + dSddq_qd_tmp + dSdq_qdd_tmp;

    Eigen::Matrix<Scalar, 6, 1> temp_vec = softrobot::Adj(softrobot::ginv(g_here)) * G_bar_;
    Q.block(0, 0, 6, 1) = L.block(0, 0, 6, 1) - softrobot::adj_xi(temp_vec) * S_tmp;

    Y.block(0, 0, 6, 1) = R.block(0, 0, 6, 1) + Sd_tmp + softrobot::adj_xi(eta_here) * S_tmp;

    // // Frame updates
    g_here = g_here * g_h;
    J_here = Adg_hinv_here * (J_here + S.block(0, 0, 6, S.cols()));
    Jd_here = Adg_hinv_here * (Jd_here + Sd.block(0, 0, 6, Sd.cols()) + softrobot::adj_xi(eta_here) * S.block(0, 0, 6, S.cols()));
    eta_here = Adg_hinv_here * eta_p;
    etad_here = Adg_hinv_here * etad_p;

    R_Bhere = Adg_hinv_here * (R_Bhere + R.block(0, 0, 6, R.cols()));
    L_Bhere = Adg_hinv_here * (L_Bhere + L.block(0, 0, 6, L.cols()));
    Q_Bhere = Adg_hinv_here * (Q_Bhere + Q.block(0, 0, 6, Q.cols()));
    Y_Bhere = R_Bhere + Jd_here;
    Adg_hinv.block(0, 0, 6, Adg_hinv.cols()) = Adg_hinv_here;

    ++ij;
    ++ic;

    for (int i = 1; i < np_; ++i)
    {
      Scalar h = (Xs_[i] - Xs_[i - 1])*L_;
      Scalar X = Xs_[i - 1];
      // std::cout<<X<<"\n";
      // Magnus expansion
      const auto &B_Z1 = B_matrices_[i - 1];
      const auto &B_Z2 = B_matrices_[i + np_ - 1];

      // Set segment at index ic
      g.block(4 * (ic - 1), 0, 4, 4) = g_here;
      J.block(6 * (ic - 1), 0, 6, J.cols()) = J_here;
      if(i==1)
      {Jf = J_here;
      gf = g_here;}
      // std::cout<<"Debug:"<<J_here<<"\n";
      // std::cout<<"Debug2:"<<J<<"\n";
      Jd.block(6 * (ic - 1), 0, 6, Jd.cols()) = Jd_here;
      eta.block(6 * (ic - 1), 0, 6, 1) = eta_here;
      etad.block(6 * (ic - 1), 0, 6, 1) = etad_here;
      
      
      L_B.block(6 * (ic - 1), 0, 6, L_Bhere.cols()) = L_Bhere;
      R_B.block(6 * (ic - 1), 0, 6, R_Bhere.cols()) = R_Bhere;
      Q_B.block(6 * (ic - 1), 0, 6, Q_Bhere.cols()) = Q_Bhere;
      Y_B.block(6 * (ic - 1), 0, 6, Y_B.cols()) = R_Bhere + Jd_here;

      ++ic;

      Eigen::Matrix<Scalar, 6, 1> omega_tmp;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_tmp(6, 1);
      Eigen::Matrix<Scalar, 4, 4> g_h;
      Eigen::Matrix<Scalar, 6, 6> T_tmp;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> S_tmp(6, 1);
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Sd_tmp(6, 1);
      Eigen::Matrix<Scalar, 4, 1> f_tmp;
      Eigen::Matrix<Scalar, 4, 1> fd_tmp;
      Eigen::Matrix<Scalar, 24, 6> adjOmegap_tmp;
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSdq_qd_tmp(6, 1);
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSdq_qdd_tmp(6, 1);
      Eigen::Matrix<Scalar, 6, Eigen::Dynamic> dSddq_qd_tmp(6, 1);

      softrobot::compute_forward_pass_terms(
        h, B_Z1, B_Z2, qs, qsd, qsdd, xi_star_soft_,
        omega_tmp, Z_tmp, g_h, T_tmp, S_tmp, Sd_tmp,
        f_tmp, fd_tmp, adjOmegap_tmp,
        dSdq_qd_tmp, dSdq_qdd_tmp, dSddq_qd_tmp);

        // std::cout<<"gh \n"<<g_h<<"\n";

       
      

      auto Adg_hinv_here = softrobot::Adj(softrobot::ginv(g_h));
      omega.col(ij-1) = omega_tmp;
      Z.block((ij - 1) * 6, 1, 6, ndof_ - 1) = Z_tmp;
      T.block((ij - 1) * 6, 0, 6, 6) = T_tmp;
      S.block((ij - 1) * 6, 1, 6, ndof_ - 1) = S_tmp;
      Sd.block((ij - 1) * 6, 1, 6, ndof_ - 1) = Sd_tmp;
      f.col(ij-1) = f_tmp;
      fd.col(ij-1) = fd_tmp;
      adjOmegap.block((ij - 1) * 24, 0, 24, 6) = adjOmegap_tmp;
      dSdq_qd.block((ij - 1) * 6, 1, 6, ndof_ - 1) = dSdq_qd_tmp;
      dSdq_qdd.block((ij - 1) * 6, 1, 6, ndof_ - 1) = dSdq_qdd_tmp;
      dSddq_qd.block((ij - 1) * 6, 1, 6, ndof_ - 1) = dSddq_qd_tmp;


      // ComputeForwardPassTerms_mex equivalent (already done before this block)

      // Forward dynamics updates
      Eigen::Matrix<Scalar, 6, 1> S_block = S.block(6*(ij-1), 1, 6, S.cols()-1) * qsd;
      eta_p  = eta_here + S_tmp * qsd;

      

      etad_p = etad_here
             + S.block(6*(ij-1), 1, 6, S.cols()-1) * qsdd
             + softrobot::adj_xi(eta_here) * S.block(6*(ij-1), 1, 6, S.cols()-1) * qsd
             + Sd.block(6*(ij-1), 1, 6, Sd.cols()-1) * qsd;

      R.block(6*(ij-1), 1, 6, R.cols()-1) = softrobot::adj_xi(eta_p) * S.block(6*(ij-1), 1, 6, S.cols()-1)
                                         + dSdq_qd.block(6*(ij-1), 1, 6, dSdq_qd.cols()-1);

      L.block(6*(ij-1), 1, 6, L.cols()-1) = softrobot::adj_xi(etad_p) * S.block(6*(ij-1), 1, 6, S.cols()-1)
                                         + softrobot::adj_xi(eta_p) * R.block(6*(ij-1), 1, 6, R.cols()-1)
                                         + softrobot::adj_xi(eta_here) * dSdq_qd.block(6*(ij-1), 1, 6, dSdq_qd.cols()-1)
                                         + dSddq_qd.block(6*(ij-1), 1, 6, dSddq_qd.cols()-1)
                                         + dSdq_qdd.block(6*(ij-1), 1, 6, dSdq_qdd.cols()-1);

      Eigen::Matrix<Scalar, 6, 1> temp_vec = softrobot::Adj(softrobot::ginv(g_here)) * G_bar_;

      Q.block(6*(ij-1), 1, 6, Q.cols()-1) = L.block(6*(ij-1), 1, 6, L.cols()-1)
                                         - softrobot::adj_xi(temp_vec) * S.block(6*(ij-1), 1, 6, S.cols()-1);

      Y.block(6*(ij-1), 1, 6, Y.cols()-1) = R.block(6*(ij-1), 1, 6, R.cols()-1)
                                         + Sd.block(6*(ij-1), 1, 6, Sd.cols()-1)
                                         + softrobot::adj_xi(eta_here) * S.block(6*(ij-1), 1, 6, S.cols()-1);

      // // Frame transformation updates
      g_here   = g_here * g_h;
      J_here   = Adg_hinv_here * (J_here + S.block(6*(ij-1), 0, 6, S.cols()));

      Jd_here  = Adg_hinv_here * (Jd_here + Sd.block(6*(ij-1), 0, 6, Sd.cols()) + softrobot::adj_xi(eta_here) * S.block(6*(ij-1), 0, 6, S.cols()));
      eta_here = Adg_hinv_here * eta_p;
      etad_here= Adg_hinv_here * etad_p;

      R_Bhere = Adg_hinv_here * (R_Bhere + R.block(6*(ij-1), 0, 6, R.cols()));
      L_Bhere = Adg_hinv_here * (L_Bhere + L.block(6*(ij-1), 0, 6, L.cols()));
      Q_Bhere = Adg_hinv_here * (Q_Bhere + Q.block(6*(ij-1), 0, 6, Q.cols()));
      Y_Bhere = R_Bhere + Jd_here;

      Adg_hinv.block(6*(ij-1), 0, 6, Adg_hinv.cols()) = Adg_hinv_here;

      ++ij;

      // // Generalized mass update
      // M += Ws_[i] * J_here.transpose() * M_bar_ * J_here;
    }

    // std::cout<<"M FROM GRADIENTS\n"<<M<<"\n";
    

    g.block(4 * (ic - 1), 0, 4, 4) = g_here;
    J.block(6 * (ic - 1), 0, 6, J.cols()) = J_here;
    Jd.block(6 * (ic - 1), 0, 6, Jd.cols()) = Jd_here;
    eta.block(6 * (ic - 1), 0, 6, 1) = eta_here;
    etad.block(6 * (ic - 1), 0, 6, 1) = etad_here;

    L_B.block(6 * (ic - 1), 0, 6, ndof_) = L_Bhere;
    R_B.block(6 * (ic - 1), 0, 6, ndof_) = R_Bhere;
    Q_B.block(6 * (ic - 1), 0, 6, ndof_) = Q_Bhere;
    Y_B.block(6 * (ic - 1), 0, 6, ndof_) = R_Bhere + Jd_here;


    // Backward pass initialization
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dID_dq   = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dID_dqd  = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dID_dqdd = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);

    Eigen::Matrix<Scalar, 6, 6> M_C = Eigen::Matrix<Scalar, 6, 6>::Zero();
    Eigen::Matrix<Scalar, 6, 6> N_C = Eigen::Matrix<Scalar, 6, 6>::Zero();
    Eigen::Matrix<Scalar, 6, 1> F_C = Eigen::Matrix<Scalar, 6, 1>::Zero();

    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> P_S = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> U_S = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> V_S = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, 6, Eigen::Dynamic> W_S = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M_ap1; 
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> F_ap1; 
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> N_ap1; 

    ij = nj;
    ic = nc - 1;


    for (int i = np_ - 2; i >= 0; --i) {

    Scalar h = (Xs_[i + 1] - Xs_[i])*L_;
    Scalar X = Xs_[i];

    // Range blocks
    int idx6 = (ij - 1) * 6;
    int ic6 = (ic - 1) * 6;
    Eigen::Index block_cols = ndof_ - 1;

    Eigen::Matrix<Scalar, 6, 6> coAdgstep = Adg_hinv.block((ij - 1) * 6, 0, 6, 6).transpose();

    Eigen::Matrix<Scalar, 4, 4> g_here = g.block(ic * 4, 0, 4, 4);

    Eigen::Matrix<Scalar, 6, 1> omega_here = omega.col(ij - 1);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Z_here = Z.block(idx6, 1, 6, block_cols);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> T_here = T.block(idx6, 0, 6, 6);
    Eigen::Matrix<Scalar, 4, 1> f_here = f.col(ij - 1);
    Eigen::Matrix<Scalar, 4, 1> fd_here = fd.col(ij - 1);
    Eigen::Matrix<Scalar, 24, 6> adjOmegap_here = adjOmegap.block((ij - 1) * 24, 0, 24, 6);

    M_ap1 = Ws_[i+1] * M_bar_;
    F_ap1 =
        -M_ap1 * softrobot::Adj(softrobot::ginv(g_here)) * G_bar_;

    Eigen::Matrix<Scalar, 6, 1> eta_ic = eta.block(6 * ic, 0, 6, 1);
    Eigen::Matrix<Scalar, 6, 1> etad_ic = etad.block(6 * ic, 0, 6, 1);
    Eigen::Matrix<Scalar, 6, 1> temp_vec = M_ap1 * eta_ic;
    N_ap1 =
        softrobot::coadjbar(temp_vec) +
        softrobot::adjCo(eta_ic) * M_ap1 -
        M_ap1 * softrobot::adj_xi(eta_ic);
    
    F_ap1 += M_ap1 * etad_ic + softrobot::adjCo(eta_ic) * M_ap1 * eta_ic;
     

    M_C = coAdgstep * (M_ap1 + M_C) * Adg_hinv.block((ij - 1) * 6, 0, 6, 6);
    N_C = coAdgstep * (N_ap1 + N_C) * Adg_hinv.block((ij - 1) * 6, 0, 6, 6);
    F_C = coAdgstep * (F_ap1 + F_C);
    


    // Matrix product updates
    P_S = coAdgstep * P_S;
    U_S = coAdgstep * U_S;
    V_S = coAdgstep * V_S;
    W_S = coAdgstep * W_S;

    

    P_S.block(0, 1, 6, block_cols) += softrobot::coadjbar(F_C) * S.block(idx6, 1, 6, block_cols);
    U_S.block(0, 1, 6, block_cols) += N_C * R.block(idx6, 1, 6, block_cols) + M_C * Q.block(idx6, 1, 6, block_cols);
    V_S.block(0, 1, 6, block_cols) += N_C * S.block(idx6, 1, 6, block_cols) + M_C * Y.block(idx6, 1, 6, block_cols);
    W_S.block(0, 1, 6, block_cols) += M_C * S.block(idx6, 1, 6, block_cols);

    // Retrieve precomputed B matrices
    const auto& B_Z1 = B_matrices_[i];
    const auto& B_Z2 = B_matrices_[i + np_];


    auto dSTdq_FC = softrobot::compute_dSTdqFC(
        h,
        omega_here,
        B_Z1,
        B_Z2,
        Z_here,
        T_here,
        f_here,
        fd_here,
        adjOmegap_here,
        F_C);

    
       
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dSTdq_FC_full = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_ - 1, ndof_);
    dSTdq_FC_full.block(0, 1, ndof_ - 1, ndof_ - 1) = dSTdq_FC;
    dID_dq.block(1, 0, ndof_ - 1, ndof_) +=
        dSTdq_FC_full + S.block(idx6, 1, 6, block_cols).transpose() *
        (N_C * R_B.block(ic6, 0, 6, ndof_) + M_C * Q_B.block(ic6, 0, 6, ndof_) + U_S + P_S);

    dID_dqd.block(1, 0, ndof_ - 1, ndof_) +=
        S.block(idx6, 1, 6, block_cols).transpose() *
        (N_C * J.block(ic6, 0, 6, ndof_) + M_C * Y_B.block(ic6, 0, 6, ndof_) + V_S);

    dID_dqdd.block(1, 0, ndof_ - 1, ndof_) +=
        S.block(idx6, 1, 6, block_cols).transpose() *
        (M_C * J.block(ic6, 0, 6, ndof_) + W_S);

    --ic;
    --ij;
}
// Final step (rigid segment)

// The point added when crossing the joint is the base of the soft link (X = 0), whose
// quadrature weight Ws_[0] is zero (calc() gives it no inertia either). Reset the per-point
// terms so the first Gauss point's inertia from the last loop iteration is not counted twice.
M_ap1.setZero(6, 6);
N_ap1.setZero(6, 6);
F_ap1.setZero(6, 1);

// Range blocks
int idx6 = (ij - 1) * 6;
int ic6 = (ic-1) * 6;
Eigen::Index block_cols = 1;

Eigen::Matrix<Scalar, 6, 6> coAdgstep = Adg_hinv.block((ij - 1) * 6, 0, 6, 6).transpose();

g_here = g.block(ic * 4, 0, 4, 4);

Eigen::Matrix<Scalar, 6, 1> omega_here = omega.col(ij - 1);
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Z_here = Z.block(idx6, 0, 6, block_cols);
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> T_here = T.block(idx6, 0, 6, 6);
Eigen::Matrix<Scalar, 4, 1> f_here = f.col(ij - 1);
Eigen::Matrix<Scalar, 4, 1> fd_here = fd.col(ij - 1);
Eigen::Matrix<Scalar, 24, 6> adjOmegap_here = adjOmegap.block((ij - 1) * 24, 0, 24, 6);



M_C = coAdgstep * (M_ap1 + M_C) * Adg_hinv.block((ij - 1) * 6, 0, 6, 6);
N_C = coAdgstep * (N_ap1 + N_C) * Adg_hinv.block((ij - 1) * 6, 0, 6, 6);
F_C = coAdgstep * (F_ap1 + F_C);

// Transform propagation
P_S = coAdgstep * P_S;
U_S = coAdgstep * U_S;
V_S = coAdgstep * V_S;
W_S = coAdgstep * W_S;


// Scalar column updates
P_S.col(0) += softrobot::coadjbar(F_C) * S.block(idx6, 0, 6, 1);
U_S.col(0) += N_C * R.block(idx6, 0, 6, 1) + M_C * Q.block(idx6, 0, 6, 1);
V_S.col(0) += N_C * S.block(idx6, 0, 6, 1) + M_C * Y.block(idx6, 0, 6, 1);
W_S.col(0) += M_C * S.block(idx6, 0, 6, 1);



// Final dSTdq for rigid part
auto dSTdq_FC_rigid = softrobot::compute_dSTdqFCRigid(
    omega_here,
    Z_here,
    T_here,
    f_here,
    fd_here,
    adjOmegap_here,
    F_C);

Eigen::Matrix<Scalar, 1, Eigen::Dynamic> dSTdq_FC_full = Eigen::Matrix<Scalar, 1, Eigen::Dynamic>::Zero(1, ndof_);
dSTdq_FC_full(0, 0) = dSTdq_FC_rigid(0);

// Final updates to derivatives
dID_dq.row(0) += dSTdq_FC_full +
    S.block(idx6, 0, 6, 1).transpose() *
    (N_C * R_B.block(ic6, 0, 6, ndof_) + M_C * Q_B.block(ic6, 0, 6, ndof_) + U_S + P_S);

dID_dqd.row(0) += S.block(idx6, 0, 6, 1).transpose() *
    (N_C * J.block(ic6, 0, 6, ndof_) + M_C * Y_B.block(ic6, 0, 6, ndof_) + V_S);
// std::cout<<"Debug:"<<omega_here <<"\n";
// std::cout<<"Debug:"<<Z_here <<"\n";
// std::cout<<"Debug:"<<T_here <<"\n";
// std::cout<<"Debug:"<<f_here <<"\n";
// std::cout<<"Debug:"<<fd_here <<"\n";
// std::cout<<"Debug:"<<adjOmegap_here <<"\n";


dID_dqdd.row(0) += S.block(idx6, 0, 6, 1).transpose() *
    (M_C * J.block(ic6, 0, 6, ndof_) + W_S);

    // Control terms
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dtau_dq   = -K_;
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dtau_dqd  = -D_;
Eigen::Matrix<Scalar, Eigen::Dynamic, 1> dtau_du = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(ndof_);
dtau_du(0) = 1;
// gf.template block<3, 1>(0, 3).setZero(); // g(1:3,4) = zeros(3,1);
//     Eigen::Matrix<Scalar, 6, 1> wrench = Eigen::Matrix<Scalar, 6, 1>::Zero();
//     wrench(1) = 1;
//     // Eigen::Matrix<Scalar, Eigen::Dynamic, 1> F = Jf.transpose() * softrobot::coAdj(softrobot::ginv(gf)) * wrench;

// dtau_du = Jf.transpose() * softrobot::coAdj(softrobot::ginv(gf)) * wrench;

Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> B = dtau_du;
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M = dID_dqdd;

// std::cout<<M2<<"\n";

// Solve for feedback gains
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dFDdq = M.ldlt().solve(dtau_dq - dID_dq);
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dFDdqd = M.ldlt().solve(dtau_dqd - dID_dqd);

// Build continuous system matrices
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> fx_cont = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(2 * ndof_, 2 * ndof_);
fx_cont.block(0, ndof_, ndof_, ndof_) = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Identity(ndof_, ndof_);
fx_cont.block(ndof_, 0, ndof_, ndof_) = dFDdq;
fx_cont.block(ndof_, ndof_, ndof_, ndof_) = dFDdqd;

Eigen::Matrix<Scalar, Eigen::Dynamic, 1> fu_cont = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(2 * ndof_);
fu_cont.tail(ndof_) = M.ldlt().solve(B);

// === DEBUG PRINTS FOR GRADIENTS ===
// std::cout << "\n--- Gradient Debug ---\n";
// std::cout << "dID_dq:\n" << dID_dq << "\n";
// std::cout << "dID_dqd:\n" << dID_dqd << "\n";
// std::cout << "dID_dqdd:\n" << dID_dqdd << "\n";

// std::cout << "dtau_dq:\n" << dtau_dq << "\n";
// std::cout << "dtau_dqd:\n" << dtau_dqd << "\n";
// std::cout << "dtau_du:\n" << dtau_du.transpose() << "\n";

// std::cout << "fx_cont:\n" << fx_cont << "\n";

// Discrete-time linearization
// data->Fx = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Identity(2 * ndof_, 2 * ndof_) + fx_cont * dt_;
// data->Fu = fu_cont * dt_;

  const int n = ndof_;
  const Scalar dt = dt_;

  const auto& Aq = dFDdq;    // n x n
  const auto& Av = dFDdqd;   // n x n
  const VectorXs Au = M.ldlt().solve(B); // n x 1  (or n x nu if multi-input)

  // Fx (2n x 2n)
  data->Fx.setZero(2*n, 2*n);

  // q_next wrt q, v
  data->Fx.block(0,0,   n,n) = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Identity(n,n) + dt*dt * Aq;
  data->Fx.block(0,n,   n,n) = dt * Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Identity(n,n) + dt*dt * Av;

  // v_next wrt q, v
  data->Fx.block(n,0,   n,n) = dt * Aq;
  data->Fx.block(n,n,   n,n) = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Identity(n,n) + dt * Av;

  // Fu (2n x nu); for your scalar input, nu=1
  data->Fu.setZero(2*n, nu_);
  data->Fu.block(0,0, n,nu_) = dt*dt * Au; // q_next wrt u
  data->Fu.block(n,0, n,nu_) = dt    * Au; // v_next wrt u



    // Gradients
    for (std::size_t i = 0; i < 2 * ndof_; ++i)
    {
      data->Lx[i] = cost_weights_[i] * cost_weights_[i] * (x[i] - x_goal_[i] );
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
  softrobot::shared_ptr<typename ActionModelRSoftLinkTpl<Scalar>::ActionDataAbstract>
  ActionModelRSoftLinkTpl<Scalar>::createData()
  {
    return softrobot::make_shared<Data>(this);
  }

  template <typename Scalar>
  bool ActionModelRSoftLinkTpl<Scalar>::checkData(
      const softrobot::shared_ptr<ActionDataAbstract> &data)
  {
    return static_cast<bool>(softrobot::dynamic_pointer_cast<Data>(data));
  }

  template <typename Scalar>
  typename ActionModelRSoftLinkTpl<Scalar>::Scalar
  ActionModelRSoftLinkTpl<Scalar>::get_dt() const
  {
    return dt_;
  }

  template <typename Scalar>
  void ActionModelRSoftLinkTpl<Scalar>::set_dt(const Scalar dt)
  {
    dt_ = dt;
  }

  template <typename Scalar>
  template <typename NewScalar>
  ActionModelRSoftLinkTpl<NewScalar>
  ActionModelRSoftLinkTpl<Scalar>::cast() const
  {
    return ActionModelRSoftLinkTpl<NewScalar>();
  }

  template <typename Scalar>
  void ActionModelRSoftLinkTpl<Scalar>::print(std::ostream &os) const
  {
    os << "ActionModelRSoftLink {dt=" << dt_ << "}";
  }

} // namespace crocoddyl

#endif // SOFTROBOT_ACTION_MODEL_RSOFT_LINK_HXX_
