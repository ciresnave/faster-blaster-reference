#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vclog10"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vclog10((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) (clogf((VALUE)) / 2.302585092994046f)
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(0.25f, -0.5f), csetf(-0.75f, 0.125f), csetf(0.5f, 0.5f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 1e-5f

#include "vmath_complex_float_unary_ref_test_template.h"