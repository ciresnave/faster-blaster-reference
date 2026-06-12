#define VMATH_DOUBLE_UNARY_LABEL "fb_vdatanh"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdatanh((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) atanh((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS -0.5, 0.0, 0.5
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"