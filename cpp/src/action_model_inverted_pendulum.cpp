#include "softrobot/action_model_inverted_pendulum.hpp"

namespace crocoddyl {

template class CROCODDYL_DLLAPI ActionModelInvertedPendulumTpl<double>;
template struct CROCODDYL_DLLAPI ActionDataInvertedPendulumTpl<double>;

template class CROCODDYL_DLLAPI ActionModelInvertedPendulumTpl<float>;
template struct CROCODDYL_DLLAPI ActionDataInvertedPendulumTpl<float>;

}  // namespace crocoddyl
