#define VMATH_UNARY_ALIAS_LABEL "fb_vcos"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vcos((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vscos((N), (X), (Y))
#define VMATH_UNARY_INPUTS -1.0f, 0.0f, 1.0f
#define VMATH_UNARY_TOL 1e-6f

#include "vmath_unary_alias_test_template.h"