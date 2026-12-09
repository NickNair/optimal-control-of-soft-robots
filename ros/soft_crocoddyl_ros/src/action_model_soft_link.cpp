#include "soft_crocoddyl_ros/action_model_soft_link.hpp"

namespace crocoddyl {

template class ActionModelSoftLinkTpl<double>;
template struct ActionDataSoftLinkTpl<double>;

template class ActionModelSoftLinkTpl<float>;
template struct ActionDataSoftLinkTpl<float>;

}  // namespace crocoddyl
