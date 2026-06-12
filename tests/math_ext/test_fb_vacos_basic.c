#define VMATH_UNARY_ALIAS_LABEL "fb_vacos"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vacos((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vsacos((N), (X), (Y))
#define VMATH_UNARY_INPUTS -0.5f, 0.0f, 0.5f
#define VMATH_UNARY_TOL 1e-6f

#include "vmath_unary_alias_test_template.h"