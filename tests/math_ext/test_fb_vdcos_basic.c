#define VMATH_DOUBLE_UNARY_LABEL "fb_vdcos"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdcos((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) cos((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS -1.0, 0.0, 1.0
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"