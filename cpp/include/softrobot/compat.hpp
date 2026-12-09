// Lets the action models build against both Crocoddyl 3.x (std::shared_ptr) and
// Crocoddyl 1.x/2.x (boost::shared_ptr, e.g. the version used with ROS Noetic).
#pragma once

#include <crocoddyl/config.hh>

#if CROCODDYL_MAJOR_VERSION >= 3
#include <memory>
#include <crocoddyl/core/macros.hpp>
#else
#include <boost/make_shared.hpp>
#include <boost/shared_ptr.hpp>
#endif

namespace softrobot {

#if CROCODDYL_MAJOR_VERSION >= 3
using std::dynamic_pointer_cast;
using std::make_shared;
using std::shared_ptr;
#else
using boost::dynamic_pointer_cast;
using boost::make_shared;
using boost::shared_ptr;
#endif

}  // namespace softrobot

// Macros introduced in Crocoddyl 3: no-ops on older versions.
#ifndef CROCODDYL_DERIVED_CAST
#define CROCODDYL_DERIVED_CAST(base, derived)
#endif
#ifndef CROCODDYL_DECLARE_EXTERN_TEMPLATE_CLASS
#define CROCODDYL_DECLARE_EXTERN_TEMPLATE_CLASS(cls)
#endif
#ifndef CROCODDYL_DECLARE_EXTERN_TEMPLATE_STRUCT
#define CROCODDYL_DECLARE_EXTERN_TEMPLATE_STRUCT(cls)
#endif
