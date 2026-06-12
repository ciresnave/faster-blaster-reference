#define VMATH_DOUBLE_UNARY_LABEL "fb_vderfc"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vderfc((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) erfc((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS -1.0, 0.0, 1.0
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"