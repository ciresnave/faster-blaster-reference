#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vcpow2o3"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vcpow2o3((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) cpowf((VALUE), csetf(0.666666666667f, 0.0f))
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(0.25f, -0.5f), csetf(-0.75f, 0.125f), csetf(0.5f, 0.5f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 1e-5f

#include "vmath_complex_float_unary_ref_test_template.h"