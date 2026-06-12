#define VMATH_UNARY_EQUIV_LABEL "fb_vsinvsqrt"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsinvsqrt((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vinvsqrt((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 1.0f, 4.0f, 9.0f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"