#define VMATH_DOUBLE_UNARY_LABEL "fb_vdlog2"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdlog2((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) log2((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS 0.5, 1.0, 8.0
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"