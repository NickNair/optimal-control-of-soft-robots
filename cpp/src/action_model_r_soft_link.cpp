#include "softrobot/action_model_r_soft_link.hpp"

namespace crocoddyl {

template class CROCODDYL_DLLAPI ActionModelRSoftLinkTpl<double>;
template struct CROCODDYL_DLLAPI ActionDataRSoftLinkTpl<double>;

template class CROCODDYL_DLLAPI ActionModelRSoftLinkTpl<float>;
template struct CROCODDYL_DLLAPI ActionDataRSoftLinkTpl<float>;

}  // namespace crocoddyl
