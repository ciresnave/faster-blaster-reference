#define VMATH_UNARY_ALIAS_LABEL "fb_vgamma"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vgamma((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vsgamma((N), (X), (Y))
#define VMATH_UNARY_INPUTS 0.5f, 1.0f, 2.5f
#define VMATH_UNARY_TOL 1e-5f

#include "vmath_unary_alias_test_template.h"