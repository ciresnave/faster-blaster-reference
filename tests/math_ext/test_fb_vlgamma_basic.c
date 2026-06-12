#define VMATH_UNARY_ALIAS_LABEL "fb_vlgamma"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vlgamma((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vslgamma((N), (X), (Y))
#define VMATH_UNARY_INPUTS 0.5f, 1.0f, 2.5f
#define VMATH_UNARY_TOL 1e-5f

#include "vmath_unary_alias_test_template.h"