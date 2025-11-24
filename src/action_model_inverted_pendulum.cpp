#include "soft_crocoddyl_ros/action_model_inverted_pendulum.hpp"

namespace crocoddyl {

template class ActionModelInvertedPendulumTpl<double>;
template struct ActionDataInvertedPendulumTpl<double>;

template class ActionModelInvertedPendulumTpl<float>;
template struct ActionDataInvertedPendulumTpl<float>;

}  // namespace crocoddyl
