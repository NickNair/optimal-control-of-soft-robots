#ifndef SOFTROBOT_ACTION_MODEL_INVERTED_PENDULUM_HPP_
#define SOFTROBOT_ACTION_MODEL_INVERTED_PENDULUM_HPP_

#include "crocoddyl/core/action-base.hpp"
#include "crocoddyl/core/fwd.hpp"
#include "crocoddyl/core/states/euclidean.hpp"
#include "softrobot/compat.hpp"

namespace crocoddyl {

template <typename _Scalar>
struct ActionDataInvertedPendulumTpl;

template <typename _Scalar>
class ActionModelInvertedPendulumTpl : public ActionModelAbstractTpl<_Scalar> {
 public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW
  CROCODDYL_DERIVED_CAST(ActionModelBase, ActionModelInvertedPendulumTpl)

  typedef _Scalar Scalar;
  typedef ActionDataAbstractTpl<Scalar> ActionDataAbstract;
  typedef ActionModelAbstractTpl<Scalar> Base;
  typedef ActionDataInvertedPendulumTpl<Scalar> Data;
  typedef MathBaseTpl<Scalar> MathBase;
  typedef typename MathBase::VectorXs VectorXs;

  ActionModelInvertedPendulumTpl();
  virtual ~ActionModelInvertedPendulumTpl() = default;

  virtual void calc(const softrobot::shared_ptr<ActionDataAbstract>& data,
                    const Eigen::Ref<const VectorXs>& x,
                    const Eigen::Ref<const VectorXs>& u) override;

  virtual void calcDiff(const softrobot::shared_ptr<ActionDataAbstract>& data,
                        const Eigen::Ref<const VectorXs>& x,
                        const Eigen::Ref<const VectorXs>& u) override;

  virtual softrobot::shared_ptr<ActionDataAbstract> createData() override;
  virtual bool checkData(const softrobot::shared_ptr<ActionDataAbstract>& data) override;

  void set_cost_weights(const VectorXs& weights) { cost_weights_ = weights; }



  template <typename NewScalar>
  ActionModelInvertedPendulumTpl<NewScalar> cast() const;

  Scalar get_dt() const;
  void set_dt(const Scalar dt);

  virtual void print(std::ostream& os) const override;

 protected:
  using Base::nu_;
  using Base::state_;

 private:
  Scalar m_, l_, g_, dt_;
  VectorXs cost_weights_;
};

template <typename _Scalar>
struct ActionDataInvertedPendulumTpl : public ActionDataAbstractTpl<_Scalar> {
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  typedef _Scalar Scalar;
  typedef MathBaseTpl<Scalar> MathBase;
  typedef ActionDataAbstractTpl<Scalar> Base;

  template <template <typename Scalar> class Model>
  explicit ActionDataInvertedPendulumTpl(Model<Scalar>* const model)
      : Base(model) {
    this->Fx.setZero();
    this->Fu.setZero();
  }

  virtual ~ActionDataInvertedPendulumTpl() = default;
};

}  // namespace crocoddyl

#include "softrobot/action_model_inverted_pendulum.hxx"

CROCODDYL_DECLARE_EXTERN_TEMPLATE_CLASS(crocoddyl::ActionModelInvertedPendulumTpl)
CROCODDYL_DECLARE_EXTERN_TEMPLATE_STRUCT(crocoddyl::ActionDataInvertedPendulumTpl)

#endif  // SOFTROBOT_ACTION_MODEL_INVERTED_PENDULUM_HPP_
