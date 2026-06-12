#define VMATH_UNARY_EQUIV_LABEL "fb_vsgamma"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsgamma((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vgamma((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 0.5f, 1.0f, 2.5f
#define VMATH_UNARY_EQUIV_TOL 1e-5f

#include "vmath_unary_equiv_test_template.h"