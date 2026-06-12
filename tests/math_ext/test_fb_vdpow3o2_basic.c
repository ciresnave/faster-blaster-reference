#define VMATH_DOUBLE_UNARY_LABEL "fb_vdpow3o2"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdpow3o2((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) pow((VALUE), 1.5)
#define VMATH_DOUBLE_UNARY_INPUTS 1.0, 4.0, 9.0
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"