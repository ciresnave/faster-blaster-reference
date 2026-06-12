#define VMATH_UNARY_EQUIV_LABEL "fb_vserfinv"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vserfinv((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_verfinv((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS -0.5f, 0.0f, 0.5f
#define VMATH_UNARY_EQUIV_TOL 1e-5f

#include "vmath_unary_equiv_test_template.h"