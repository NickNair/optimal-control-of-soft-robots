#include "softrobot/action_model_soft_link.hpp"

namespace crocoddyl {

template class CROCODDYL_DLLAPI ActionModelSoftLinkTpl<double>;
template struct CROCODDYL_DLLAPI ActionDataSoftLinkTpl<double>;

template class CROCODDYL_DLLAPI ActionModelSoftLinkTpl<float>;
template struct CROCODDYL_DLLAPI ActionDataSoftLinkTpl<float>;

}  // namespace crocoddyl
