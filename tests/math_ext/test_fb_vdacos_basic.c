#define VMATH_DOUBLE_UNARY_LABEL "fb_vdacos"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdacos((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) acos((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS -0.5, 0.0, 0.5
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"