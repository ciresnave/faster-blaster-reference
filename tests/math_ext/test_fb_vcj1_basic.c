#include "vmath_complex_special_ref_helpers.h"

#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vcj1"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vcj1((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) vmath_complex_ref_j1f((VALUE))
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(0.5f, 0.25f), csetf(-1.0f, 0.5f), csetf(1.25f, -0.75f)
#define VMATH_COMPLEX_FLOAT_UNARY_SPECIAL_INPUTS csetf(NAN, 0.0f), csetf(1.0f, -0.0f), csetf(-1.0f, -0.0f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 2e-5f

#include "vmath_complex_float_unary_ref_test_template.h"
