#define VMATH_UNARY_EQUIV_LABEL "fb_vslog10"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vslog10((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vlog10((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 0.5f, 1.0f, 10.0f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"