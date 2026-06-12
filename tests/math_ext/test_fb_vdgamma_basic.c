#define VMATH_DOUBLE_UNARY_LABEL "fb_vdgamma"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdgamma((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) tgamma((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS 0.5, 1.0, 2.5
#define VMATH_DOUBLE_UNARY_TOL 1e-10

#include "vmath_double_unary_ref_test_template.h"