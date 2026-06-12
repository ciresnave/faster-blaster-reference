#define VMATH_UNARY_ALIAS_LABEL "fb_vinvsqrt"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vinvsqrt((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vsinvsqrt((N), (X), (Y))
#define VMATH_UNARY_INPUTS 1.0f, 4.0f, 9.0f
#define VMATH_UNARY_TOL 1e-6f

#include "vmath_unary_alias_test_template.h"