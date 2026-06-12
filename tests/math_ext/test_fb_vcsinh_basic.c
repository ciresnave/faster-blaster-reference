#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vcsinh"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vcsinh((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) csinhf((VALUE))
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(0.25f, -0.5f), csetf(-0.75f, 0.125f), csetf(0.5f, 0.5f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 1e-5f

#include "vmath_complex_float_unary_ref_test_template.h"