#define VMATH_UNARY_EQUIV_LABEL "fb_vsexp2"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsexp2((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vexp2((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS -1.0f, 0.0f, 1.0f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"