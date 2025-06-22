#ifndef SOFTROBOT_ACTION_MODEL_SOFT_LINK_HPP_
#define SOFTROBOT_ACTION_MODEL_SOFT_LINK_HPP_

#include "crocoddyl/core/action-base.hpp"
#include "crocoddyl/core/fwd.hpp"
#include "crocoddyl/core/states/euclidean.hpp"

namespace crocoddyl {

template <typename Scalar>
struct SoftLinkParams {
  int ndof = 2;
  int np = 10;
  Scalar dt = 0.01;
  Scalar mass = 1.0;
  Scalar stiffness = 1.0;
  Scalar damping = 0.1;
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
  

  virtual void calc(const std::shared_ptr<ActionDataAbstract>& data,
                    const Eigen::Ref<const VectorXs>& x,
                    const Eigen::Ref<const VectorXs>& u) override;

  virtual void calcDiff(const std::shared_ptr<ActionDataAbstract>& data,
                        const Eigen::Ref<const VectorXs>& x,
                        const Eigen::Ref<const VectorXs>& u) override;

  virtual std::shared_ptr<ActionDataAbstract> createData() override;
  virtual bool checkData(const std::shared_ptr<ActionDataAbstract>& data) override;

  void set_cost_weights(const VectorXs& weights) { cost_weights_ = weights; }

  Scalar get_dt() const;
  void set_dt(const Scalar dt);

  template <typename NewScalar>
  ActionModelSoftLinkTpl<NewScalar> cast() const;

  virtual void print(std::ostream& os) const override;

 protected:
  using Base::nu_;
  using Base::state_;

 private:
  Scalar dt_;
  VectorXs cost_weights_;
  int ndof_, nc_;
  Scalar m_, k_, d_;
  Eigen::VectorXd Xs_, Ws_;
  Eigen::Matrix<Scalar, 6, 1> xi_star_;
  int np_;
  Eigen::Matrix4d g_init_;
  std::vector<Eigen::Matrix<Scalar, 6, Eigen::Dynamic>> B_matrices_;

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
