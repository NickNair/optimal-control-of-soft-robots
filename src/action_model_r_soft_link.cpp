#include "soft_crocoddyl_ros/action_model_r_soft_link.hpp"

namespace crocoddyl {

template class ActionModelRSoftLinkTpl<double>;
template struct ActionDataRSoftLinkTpl<double>;

template class ActionModelRSoftLinkTpl<float>;
template struct ActionDataRSoftLinkTpl<float>;

}  // namespace crocoddyl
