#define VMATH_UNARY_ALIAS_LABEL "fb_vpow3o2"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vpow3o2((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vspow3o2((N), (X), (Y))
#define VMATH_UNARY_INPUTS 1.0f, 4.0f, 9.0f
#define VMATH_UNARY_TOL 1e-5f

#include "vmath_unary_alias_test_template.h"