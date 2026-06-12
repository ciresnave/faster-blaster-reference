#define VMATH_UNARY_ALIAS_LABEL "fb_verfinv"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_verfinv((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vserfinv((N), (X), (Y))
#define VMATH_UNARY_INPUTS -0.5f, 0.0f, 0.5f
#define VMATH_UNARY_TOL 1e-5f

#include "vmath_unary_alias_test_template.h"