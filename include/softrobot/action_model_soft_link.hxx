#ifndef SOFTROBOT_ACTION_MODEL_SOFT_LINK_HXX_
#define SOFTROBOT_ACTION_MODEL_SOFT_LINK_HXX_

#include "softrobot/action_model_soft_link.hpp"
#include "softrobot/utils/gauss_quadrature.hpp"
#include "softrobot/utils/magnus.hpp"
#include "softrobot/utils/exp_map_T_map_d.hpp"


namespace crocoddyl {

// template <typename Scalar>
// ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl()
//     : Base(std::make_shared<StateVectorTpl<Scalar>>(4), 1, 5),
//       dt_(Scalar(0.01)), cost_weights_(VectorXs::Ones(5)) {}

template <typename Scalar>
ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl()
    : Base(std::make_shared<StateVectorTpl<Scalar>>(4), 1),
      dt_(0.01),
      ndof_(2),
      np_(10),
      mass_density_(1e3),
      radius_(0.03),
      stiffness_(1e6),
      damping_(1e4){
  // Provide default values and state size for 2-DoF model
}

template <typename Scalar>
ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl(const SoftLinkParams<Scalar>& params)
    : Base(std::make_shared<StateVectorTpl<Scalar>>(2 * params.ndof), 1),
      dt_(params.dt),
      ndof_(params.ndof),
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

    double r_2 = radius_*radius_;
    double r_4 = r_2 * r_2;
    double Jy = (M_PI/4)*r_4;
    double Jz = Jy; 
    double Jx = Jy + Jz;
    double A = M_PI*r_2;

    double v = 0.5;                  
    double G = stiffness_ / (2*(1 + v));

   
    M_bar_ = mass_density_ * (Eigen::Matrix<Scalar, 6, 1>() << Jx, Jy, Jz, A, A, A).finished().asDiagonal();
    G_bar_ << 0, 0, 0, 0, 0, -9.81;

    Eigen::Matrix<Scalar, 6, 6> Sigma = (Eigen::Matrix<Scalar, 6, 1>() << G * Jx, stiffness_ *Jy, stiffness_ *Jz, stiffness_ * A, G * A, G * A).finished().asDiagonal() ;
    Eigen::Matrix<Scalar, 6, 6> Upsilon = damping_ * (Eigen::Matrix<Scalar, 6, 1>() << Jx, 3 *Jy, 3 *Jz, 3 * A,  A, A).finished().asDiagonal() ;

  // Debug print
  std::cout << "Gauss Quadrature Output:\n";
  
  std::cout << "Xs = " << Xs_ << std::endl;
  std::cout << "Ws = " << Ws_ << std::endl;
   std::cout << "Sigma = " << Sigma << std::endl;
  // std::cout << "np = " << np_ << std::endl;
   Eigen::Matrix<Scalar, 6, Eigen::Dynamic> B_X(6, ndof_);
  B_matrices_.resize(2 *np_- 1);
  K_ = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_); ; 
  D_ = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_); ; 
  for (int i = 1; i < np_; ++i) {
    Scalar X = Xs_[i - 1];
    Scalar h = Xs_[i] - Xs_[i - 1];

    Scalar x1 = X + h * (Scalar(0.5) - std::sqrt(Scalar(3.0)) / Scalar(6.0));
    Scalar x2 = X + h * (Scalar(0.5) + std::sqrt(Scalar(3.0)) / Scalar(6.0));
    B_matrices_[i - 1] = params.compute_B(x1);
    B_matrices_[i + np_ - 1] = params.compute_B(x2);
    B_X = params.compute_B(X);
    K_ = K_ + Ws_[i-1]*B_X.transpose()*Sigma*B_X;
    D_ = D_ + Ws_[i-1]*B_X.transpose()*Upsilon*B_X;
   
  }


}

template <typename Scalar>
void ActionModelSoftLinkTpl<Scalar>::calc(
    const std::shared_ptr<ActionDataAbstract>& data,
    const Eigen::Ref<const VectorXs>& x,
    const Eigen::Ref<const VectorXs>& u) {
  
  Data* d = static_cast<Data*>(data.get());
  Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q = x.head(ndof_);
  Eigen::Matrix<Scalar, Eigen::Dynamic, 1> q_dot = x.tail(ndof_);
 

  Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> M = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
  Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> C = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof_, ndof_);
  Eigen::Matrix<Scalar, Eigen::Dynamic, 1> G = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>::Zero(ndof_);

  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> J = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Jd = Eigen::Matrix<Scalar, 6, Eigen::Dynamic>::Zero(6, ndof_);
  Eigen::Matrix<Scalar, 6, 1> eta = Eigen::Matrix<Scalar, 6, 1>::Zero();

  Eigen::Matrix<Scalar, 4, 4> g,g_h;
  Eigen::Matrix<Scalar, 6, 6> Tg;
  Eigen::Matrix<Scalar, 6, 6> Tgd;
  Eigen::Matrix<Scalar, 6, 1> xi1,xi2,xi1d,xi2d,xi1_dot,xi2_dot;
  Eigen::Matrix<Scalar, 6, 1> omega, omegad;
  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_h(6, ndof_);
  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term1, term2;

  g = g_init_;


  for (int i = 1; i < np_; ++i) {

  Scalar h = Xs_[i] - Xs_[i - 1];
  Scalar X = Xs_[i - 1];
  // std::cout<<X<<"\n";
  // Magnus expansion
  const auto& B_Z1 =  B_matrices_[i - 1];
  const auto& B_Z2 = B_matrices_[i + np_ - 1];

  // // Compute strains and strain rates at collocation points


  xi1 = B_Z1 * q + xi_star_;
  xi2 = B_Z2 * q + xi_star_;
  xi1d = B_Z1 * q_dot;
  xi2d = B_Z2 * q_dot;

  softrobot::Magnus(h, B_Z1, B_Z2, xi1, xi2, xi1d, xi2d,  omega, omegad, Z_h);  // Assume function fills the outputs

  // Exponential and tangent maps
  
  softrobot::exp_map_T_map_d(omega, omegad, g_h, Tg, Tgd);  // Assume function fills the outputs

  // std::cout<<g_h<<"\n";
  // Update strain Jacobian
  J =  softrobot::Adj(softrobot::ginv(g_h)) * (J + Tg * Z_h);
  
  // // Jd update
  xi1_dot = B_Z1 * q_dot;
  xi2_dot= B_Z2 * q_dot;
  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term1 = (softrobot::adj_xi(eta) * Tg + Tgd) * Z_h;
  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> term2 = Tg * ((std::sqrt(3.) * h * h / 6.) * (softrobot::adj_xi(xi1_dot)*B_Z2 - softrobot::adj_xi(xi2_dot)*B_Z1));
  Jd = softrobot::Adj(softrobot::ginv(g_h))* (Jd + term1 + term2);

  // State update
  g = g * g_h;
  eta = softrobot::Adj(softrobot::ginv(g_h)) * (eta + Tg * omegad);

  // // Dynamics
  M += Ws_[i] * J.transpose() * M_bar_ * J;
  C += Ws_[i] * J.transpose() * (softrobot::adjCo(eta) * M_bar_ * J + M_bar_ * Jd);
  G += Ws_[i] * J.transpose() * M_bar_ * softrobot::Adj(softrobot::ginv(g)) * G_bar_;
}

g.template block<3, 1>(0, 3).setZero();  // g(1:3,4) = zeros(3,1);

// Compute F = J^T * coAdj(ginv(g)) * [0; u ; 0 ; 0 ; 0 ; 0]
Eigen::Matrix<Scalar, 6, 1> wrench = Eigen::Matrix<Scalar, 6, 1>::Zero();
wrench(1) = u[0];  // second component corresponds to y-direction force

Eigen::Matrix<Scalar, Eigen::Dynamic, 1> F = J.transpose() * softrobot::coAdj(softrobot::ginv(g)) * wrench;

// Compute q_ddot using inverse or pseudoinverse of M_
VectorXs rhs = -C* q_dot - K_ * q - D_ * q_dot + G + F;
VectorXs q_ddot(ndof_);

if (!M.array().isNaN().any()) {
  Eigen::FullPivLU<Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>> lu(M);
  if (lu.rank() == ndof_) {
    q_ddot = M.ldlt().solve(rhs);  // Efficient for positive-definite M_
  } else {
    q_ddot = M.completeOrthogonalDecomposition().solve(rhs);  // Pseudo-inverse fallback
  }
} else {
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
  VectorXs xnext = x + dt_ * x_dot;  // simple Euler integration
  d->xnext = xnext;
  VectorXs r(5);
  r[0] = cost_weights_[0] * (x[0]);
  r[1] = cost_weights_[1] * x[1];
  r[2] = cost_weights_[2] * (x[2]);
  r[3] = cost_weights_[3] * x[3];
  r[4] = cost_weights_[4] * u[0];
  d->cost = Scalar(0.5) * r.dot(r);



}

template <typename Scalar>
void ActionModelSoftLinkTpl<Scalar>::calcDiff(
    const std::shared_ptr<ActionDataAbstract>& data,
    const Eigen::Ref<const VectorXs>& x,
    const Eigen::Ref<const VectorXs>& u) {
  Data* d = static_cast<Data*>(data.get());

  d->Lx = cost_weights_.head(x.size()).cwiseProduct(x);
  d->Lu[0] = cost_weights_[x.size()] * u[0];

  d->Lxx.setZero();
  d->Luu.setZero();
  for (int i = 0; i < x.size(); ++i) d->Lxx(i, i) = cost_weights_[i] * cost_weights_[i];
  d->Luu(0, 0) = cost_weights_[x.size()] * cost_weights_[x.size()];

  d->Fx.setZero();
  d->Fx.topLeftCorner(x.size() / 2, x.size() / 2).setIdentity();
  d->Fx.topRightCorner(x.size() / 2, x.size() / 2) = dt_ * Eigen::Matrix<Scalar, 2, 2>::Identity();

  d->Fu.setZero();
  d->Fu.bottomRows(2)(0, 0) = dt_;  // control only affects one acceleration component
}

template <typename Scalar>
std::shared_ptr<typename ActionModelSoftLinkTpl<Scalar>::ActionDataAbstract>
ActionModelSoftLinkTpl<Scalar>::createData() {
  return std::make_shared<Data>(this);
}

template <typename Scalar>
bool ActionModelSoftLinkTpl<Scalar>::checkData(
    const std::shared_ptr<ActionDataAbstract>& data) {
  return static_cast<bool>(std::dynamic_pointer_cast<Data>(data));
}

template <typename Scalar>
typename ActionModelSoftLinkTpl<Scalar>::Scalar
ActionModelSoftLinkTpl<Scalar>::get_dt() const {
  return dt_;
}

template <typename Scalar>
void ActionModelSoftLinkTpl<Scalar>::set_dt(const Scalar dt) {
  dt_ = dt;
}

template <typename Scalar>
template <typename NewScalar>
ActionModelSoftLinkTpl<NewScalar>
ActionModelSoftLinkTpl<Scalar>::cast() const {
  return ActionModelSoftLinkTpl<NewScalar>();
}

template <typename Scalar>
void ActionModelSoftLinkTpl<Scalar>::print(std::ostream& os) const {
  os << "ActionModelSoftLink {dt=" << dt_ << "}";
}

}  // namespace crocoddyl

#endif  // SOFTROBOT_ACTION_MODEL_SOFT_LINK_HXX_
