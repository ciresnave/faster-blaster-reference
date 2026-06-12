#define VMATH_UNARY_EQUIV_LABEL "fb_vsacos"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsacos((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vacos((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS -0.5f, 0.0f, 0.5f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"