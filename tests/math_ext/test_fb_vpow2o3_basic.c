#define VMATH_UNARY_ALIAS_LABEL "fb_vpow2o3"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vpow2o3((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vspow2o3((N), (X), (Y))
#define VMATH_UNARY_INPUTS 1.0f, 8.0f, 27.0f
#define VMATH_UNARY_TOL 1e-5f

#include "vmath_unary_alias_test_template.h"