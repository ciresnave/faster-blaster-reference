#define VMATH_UNARY_ALIAS_LABEL "fb_vlog10"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vlog10((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vslog10((N), (X), (Y))
#define VMATH_UNARY_INPUTS 0.5f, 1.0f, 10.0f
#define VMATH_UNARY_TOL 1e-6f

#include "vmath_unary_alias_test_template.h"