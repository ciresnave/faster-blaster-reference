#define VMATH_UNARY_EQUIV_LABEL "fb_vsatan"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsatan((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vatan((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS -1.0f, 0.0f, 1.0f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"