#define VMATH_UNARY_EQUIV_LABEL "fb_vsy0"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsy0((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vy0((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 0.5f, 1.0f, 2.0f
#define VMATH_UNARY_EQUIV_TOL 1e-5f

#include "vmath_unary_equiv_test_template.h"