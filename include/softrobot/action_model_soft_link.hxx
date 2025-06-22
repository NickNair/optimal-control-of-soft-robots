#ifndef SOFTROBOT_ACTION_MODEL_SOFT_LINK_HXX_
#define SOFTROBOT_ACTION_MODEL_SOFT_LINK_HXX_

#include "softrobot/action_model_soft_link.hpp"
#include "softrobot/utils/gauss_quadrature.hpp"
#include "softrobot/utils/magnus.hpp"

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
      m_(1.0),
      k_(1.0),
      g_init_(Eigen::Matrix4d::Identity()) {
  // Provide default values and state size for 2-DoF model
}

template <typename Scalar>
ActionModelSoftLinkTpl<Scalar>::ActionModelSoftLinkTpl(const SoftLinkParams<Scalar>& params)
    : Base(std::make_shared<StateVectorTpl<Scalar>>(2 * params.ndof), 1),
      dt_(params.dt),
      ndof_(params.ndof),
      nc_(params.np),
      m_(params.mass),
      k_(params.stiffness),
      d_(params.damping),
      g_init_(params.g_init)
      {
  // Additional setup if needed

 
  softrobot::gaussQuadrature<Scalar>(nc_, Xs_, Ws_, np_);
  Eigen::Matrix<Scalar, 6, 1> xi_star_ = params.xi_star.template cast<Scalar>();

  // Debug print
  std::cout << "Gauss Quadrature Output:\n";
  
  std::cout << "Xs = " << Xs_ << std::endl;
  std::cout << "Ws = " << Ws_ << std::endl;

  // std::cout << "np = " << np_ << std::endl;

  B_matrices_.resize(2 *np_- 1);

  for (int i = 1; i < np_; ++i) {
    Scalar X = Xs_[i - 1];
    Scalar h = Xs_[i] - Xs_[i - 1];

    Scalar x1 = X + h * (Scalar(0.5) - std::sqrt(Scalar(3.0)) / Scalar(6.0));
    Scalar x2 = X + h * (Scalar(0.5) + std::sqrt(Scalar(3.0)) / Scalar(6.0));
    B_matrices_[i - 1] = params.compute_B(x1);
    B_matrices_[i + np_ - 1] = params.compute_B(x2);
  }

}

template <typename Scalar>
void ActionModelSoftLinkTpl<Scalar>::calc(
    const std::shared_ptr<ActionDataAbstract>& data,
    const Eigen::Ref<const VectorXs>& x,
    const Eigen::Ref<const VectorXs>& u) {
  
  Data* d = static_cast<Data*>(data.get());
  std::cout<<"x="<<x;
  VectorXs q = x.head(ndof_);              
  VectorXs q_dot = x.tail(ndof_); 

  Eigen::MatrixXd M = Eigen::MatrixXd::Zero(ndof_, ndof_);
  Eigen::MatrixXd C = Eigen::MatrixXd::Zero(ndof_, ndof_);
  Eigen::VectorXd G = Eigen::VectorXd::Zero(ndof_);

  Eigen::MatrixXd J = Eigen::MatrixXd::Zero(6, ndof_);     
  Eigen::MatrixXd Jd = Eigen::MatrixXd::Zero(6, ndof_);     
  Eigen::MatrixXd eta =Eigen::MatrixXd::Zero(6, 1);

  for (int i = 1; i < np_; ++i) {

  Scalar h = Xs_[i] - Xs_[i - 1];
  Scalar X = Xs_[i - 1];
  // std::cout<<X<<"\n";
  // Magnus expansion
  const auto& B_Z1 =  B_matrices_[i - 1];
  const auto& B_Z2 = B_matrices_[i + np_ - 1];

  // // Compute strains and strain rates at collocation points
  Eigen::Matrix<Scalar, 6, 1> xi1 = B_Z1 * q + xi_star_;
  Eigen::Matrix<Scalar, 6, 1> xi2 = B_Z2 * q + xi_star_;
  Eigen::Matrix<Scalar, 6, 1> xi1d = B_Z1 * q_dot;
  Eigen::Matrix<Scalar, 6, 1> xi2d = B_Z2 * q_dot;

  Eigen::Matrix<Scalar, 6, 1> omega, omegad;
  Eigen::Matrix<Scalar, 6, Eigen::Dynamic> Z_h(6, ndof_);
  softrobot::Magnus(h, B_Z1, B_Z2, xi1, xi2, xi1d, xi2d,  omega, omegad, Z_h);  // Assume function fills the outputs

  // // Exponential and tangent maps
  // SE3 g_h;
  // Matrix6s T_h, Tdot_h;
  // exp_map_T_map_d(omega, omegad, g_h, T_h, Tdot_h);  // Assume function fills the outputs

  // // Update strain Jacobian
  // J = Adj(g_h.inverse()) * (J + T_h * Z_h);

  // // Access precomputed B matrices
  // const auto& B_Z1 = B_matrices[i - 1];       // X + h*(1/2 - sqrt(3)/6)
  // const auto& B_Z2 = B_matrices[i + np - 1];  // X + h*(1/2 + sqrt(3)/6)

  // // Jd update
  // Matrix6s term1 = (adj_xi(eta) * T_h + Tdot_h) * Z_h;
  // Matrix6s term2 = T_h * ((std::sqrt(3.) * h * h / 6.) *
  //                         (adj_xi(B_Z1 * q_dot) * B_Z2 - adj_xi(B_Z2 * q_dot) * B_Z1));

  // Jd = Adj(g_h.inverse()) * (Jd + term1 + term2);

  // // State update
  // g = g * g_h;
  // eta = Adj(g_h.inverse()) * (eta + T_h * omegad);

  // // Dynamics
  // M += Ws[i] * J.transpose() * prop.M_bar * J;
  // C += Ws[i] * J.transpose() * (adjCo(eta) * prop.M_bar * J + prop.M_bar * Jd);
  // G += Ws[i] * J.transpose() * prop.M_bar * Adj(g.inverse()) * prop.G_bar;
}

  // // Validate input
  // assert(x.size() == 2 * ndof_ && "State vector x has wrong dimension");
  // assert(u.size() == 1 && "Control vector u should be scalar");

  // // === Dynamics ===
  // VectorXs x_dot = VectorXs::Ones(2 * ndof_);
  // VectorXs xnext = x + dt_ * x_dot;  // simple Euler integration
  d->xnext = x;

  // // // === Cost ===
  // const std::size_t nx = x.size();
  // const std::size_t nu = u.size();
  
  // VectorXs r = VectorXs::Ones(2 * ndof_ + 1);
  // r.head(nx) = cost_weights_.head(nx).cwiseProduct(x);
  // r.segment(nx, nu) = cost_weights_.segment(nx, nu).cwiseProduct(u);
  // d->cost = Scalar(0.5) * r.dot(r);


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
