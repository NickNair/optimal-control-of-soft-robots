#ifndef SOFTROBOT_ACTION_MODEL_SOFT_LINK_HPP_
#define SOFTROBOT_ACTION_MODEL_SOFT_LINK_HPP_

#include "crocoddyl/core/action-base.hpp"
#include "crocoddyl/core/fwd.hpp"
#include "crocoddyl/core/states/euclidean.hpp"
#include "softrobot/compat.hpp"

namespace crocoddyl {

template <typename Scalar>
struct SoftLinkParams {
  int ndof = 2;
  int nu = 1;
  int np = 10;
  Scalar dt = 0.01;
  Scalar mass_density = 1e3;
  Scalar radius = 0.03;
  Scalar stiffness = 1e6;
  Scalar damping = 1e4;
  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
  Eigen::VectorXd xi_star = Eigen::VectorXd::Zero(6);
  std::function<Eigen::Matrix<Scalar, 6, Eigen::Dynamic>(Scalar)> compute_B;

};


template <typename _Scalar>
struct ActionDataSoftLinkTpl;

template <typename _Scalar>
class ActionModelSoftLinkTpl : public ActionModelAbstractTpl<_Scalar> {
 public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW
  CROCODDYL_DERIVED_CAST(ActionModelBase, ActionModelSoftLinkTpl)

  typedef _Scalar Scalar;
  typedef ActionModelAbstractTpl<Scalar> Base;
  typedef ActionDataAbstractTpl<Scalar> ActionDataAbstract;
  typedef ActionDataSoftLinkTpl<Scalar> Data;
  typedef MathBaseTpl<Scalar> MathBase;
  typedef typename MathBase::VectorXs VectorXs;

  ActionModelSoftLinkTpl();
  explicit ActionModelSoftLinkTpl(const SoftLinkParams<Scalar>& params);
  virtual ~ActionModelSoftLinkTpl() = default;
  

  virtual void calc(const softrobot::shared_ptr<ActionDataAbstract>& data,
                    const Eigen::Ref<const VectorXs>& x,
                    const Eigen::Ref<const VectorXs>& u) override;

  virtual void calcDiff(const softrobot::shared_ptr<ActionDataAbstract>& data,
                        const Eigen::Ref<const VectorXs>& x,
                        const Eigen::Ref<const VectorXs>& u) override;

  virtual softrobot::shared_ptr<ActionDataAbstract> createData() override;
  virtual bool checkData(const softrobot::shared_ptr<ActionDataAbstract>& data) override;

  void set_cost_weights(const VectorXs& weights) { cost_weights_ = weights; }

  Scalar get_dt() const;
  void set_dt(const Scalar dt);

  template <typename NewScalar>
  ActionModelSoftLinkTpl<NewScalar> cast() const;

  virtual void print(std::ostream& os) const override;

  // Disturbance config: model only stores where + what
  void set_disturbance_gauss_point(int gp) { disturb_gp_ = gp; }
  void set_disturbance_wrench(const Eigen::Matrix<Scalar,6,1>& w) { disturb_wrench_ = w; }

  // Time control stays in main(): scale=0 ⇒ off, 1 ⇒ on, or any real value
  void set_disturbance_scale(Scalar s) { disturb_scale_ = s; }
  Scalar get_disturbance_scale() const { return disturb_scale_; }

 protected:
  using Base::nu_;
  using Base::state_;

 private:
  Scalar dt_;
  VectorXs cost_weights_;
  int ndof_, nc_, nu_dim_;
  Scalar mass_density_, radius_, stiffness_, damping_;
  Eigen::VectorXd Xs_, Ws_;
  Eigen::Matrix<Scalar, 6, 1> xi_star_;
  Eigen::Matrix<Scalar, 6, 6> M_bar_;
  Eigen::Matrix<Scalar, 6, 1> G_bar_;
  int np_;
  Eigen::Matrix<Scalar, 4, 4> g_init_;
  std::vector<Eigen::Matrix<Scalar, 6, Eigen::Dynamic>> B_matrices_;
  Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> K_;
  Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> D_;
  int disturb_gp_ = -1;                                       // [0..np_-1], -1 = none
  Eigen::Matrix<Scalar,6,1> disturb_wrench_ = Eigen::Matrix<Scalar,6,1>::Zero();
  Scalar disturb_scale_ = Scalar(0);

};

template <typename _Scalar>
struct ActionDataSoftLinkTpl : public ActionDataAbstractTpl<_Scalar> {
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  typedef _Scalar Scalar;
  typedef MathBaseTpl<Scalar> MathBase;
  typedef ActionDataAbstractTpl<Scalar> Base;

  template <template <typename Scalar> class Model>
  explicit ActionDataSoftLinkTpl(Model<Scalar>* const model)
      : Base(model) {
    this->Fx.setZero();
    this->Fu.setZero();
  }

  virtual ~ActionDataSoftLinkTpl() = default;
};

}  // namespace crocoddyl

#include "softrobot/action_model_soft_link.hxx"

CROCODDYL_DECLARE_EXTERN_TEMPLATE_CLASS(crocoddyl::ActionModelSoftLinkTpl)
CROCODDYL_DECLARE_EXTERN_TEMPLATE_STRUCT(crocoddyl::ActionDataSoftLinkTpl)

#endif  // SOFTROBOT_ACTION_MODEL_SOFT_LINK_HPP_
