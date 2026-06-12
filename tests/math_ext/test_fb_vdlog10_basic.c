#define VMATH_DOUBLE_UNARY_LABEL "fb_vdlog10"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdlog10((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) log10((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS 0.5, 1.0, 10.0
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"