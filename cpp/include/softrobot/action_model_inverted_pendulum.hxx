namespace crocoddyl {

template <typename Scalar>
ActionModelInvertedPendulumTpl<Scalar>::ActionModelInvertedPendulumTpl()
    : Base(softrobot::make_shared<StateVectorTpl<Scalar>>(2), 1,3),
      m_(1.0), l_(1.0), g_(9.81), dt_(0.01), cost_weights_(VectorXs::Ones(3)) {}

template <typename Scalar>
void ActionModelInvertedPendulumTpl<Scalar>::calc(
    const softrobot::shared_ptr<ActionDataAbstractTpl<Scalar>>& data,
    const Eigen::Ref<const VectorXs>& x,
    const Eigen::Ref<const VectorXs>& u) {
  Data* d = static_cast<Data*>(data.get());
  Scalar theta = x[0], theta_dot = x[1], tau = u[0];

  Scalar inertia = m_ * l_ * l_;
  Scalar theta_ddot = (tau - m_ * g_ * l_ * sin(theta)) / inertia;

  d->xnext[0] = theta + dt_ * theta_dot;
  d->xnext[1] = theta_dot + dt_ * theta_ddot;

  d->r[0] = cost_weights_[0] * (x[0]-3.14);
  d->r[1] = cost_weights_[1] * x[1];
  d->r[2] = cost_weights_[2] * u[0];
  d->cost = Scalar(0.5) * d->r.dot(d->r);
}

template <typename Scalar>
void ActionModelInvertedPendulumTpl<Scalar>::calcDiff(
    const softrobot::shared_ptr<ActionDataAbstractTpl<Scalar>>& data,
    const Eigen::Ref<const VectorXs>& x,
    const Eigen::Ref<const VectorXs>& u) {
  Data* d = static_cast<Data*>(data.get());

  Scalar theta = x[0];
  Scalar inertia = m_ * l_ * l_;
  Scalar cost_x = cost_weights_[0] * cost_weights_[0];
  Scalar cost_dx = cost_weights_[1] * cost_weights_[1];
  Scalar cost_u = cost_weights_[2] * cost_weights_[2];

  d->Lx[0] = (x[0]-3.14) * cost_x;
  d->Lx[1] = x[1] * cost_dx;
  d->Lu[0] = u[0] * cost_u;

  d->Lxx.setZero();
  d->Lxx(0, 0) = cost_x;
  d->Lxx(1, 1) = cost_dx;
  d->Luu.setZero();
  d->Luu(0, 0) = cost_u;

  d->Fx.setZero();
  d->Fx(0, 0) = 1.;
  d->Fx(0, 1) = dt_;
  d->Fx(1, 0) = -dt_ * m_ * g_ * l_ * cos(theta) / inertia;
  d->Fx(1, 1) = 1.;

  d->Fu.setZero();
  d->Fu(1, 0) = dt_ / inertia;
}

template <typename Scalar>
softrobot::shared_ptr<ActionDataAbstractTpl<Scalar>>
ActionModelInvertedPendulumTpl<Scalar>::createData() {
  return softrobot::make_shared<Data>(this);
}

template <typename Scalar>
bool ActionModelInvertedPendulumTpl<Scalar>::checkData(
    const softrobot::shared_ptr<ActionDataAbstractTpl<Scalar>>& data) {
  return static_cast<bool>(softrobot::dynamic_pointer_cast<Data>(data));
}

template <typename Scalar>
template <typename NewScalar>
ActionModelInvertedPendulumTpl<NewScalar>
ActionModelInvertedPendulumTpl<Scalar>::cast() const {
  return ActionModelInvertedPendulumTpl<NewScalar>();
}

template <typename Scalar>
typename ActionModelInvertedPendulumTpl<Scalar>::Scalar
ActionModelInvertedPendulumTpl<Scalar>::get_dt() const {
  return dt_;
}

template <typename Scalar>
void ActionModelInvertedPendulumTpl<Scalar>::set_dt(const Scalar dt) {
  dt_ = dt;
}

template <typename Scalar>
void ActionModelInvertedPendulumTpl<Scalar>::print(std::ostream& os) const {
  os << "ActionModelInvertedPendulum {dt=" << dt_ << "}";
}

}  // namespace crocoddyl
