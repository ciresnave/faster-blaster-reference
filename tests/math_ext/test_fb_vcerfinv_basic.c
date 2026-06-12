#include "vmath_complex_special_ref_helpers.h"

#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vcerfinv"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vcerfinv((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) vmath_complex_ref_erfinvf((VALUE))
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(0.10f, 0.05f), csetf(-0.25f, 0.10f), csetf(0.35f, -0.05f)
#define VMATH_COMPLEX_FLOAT_UNARY_SPECIAL_INPUTS csetf(NAN, 0.0f), csetf(0.25f, -0.0f), csetf(-0.25f, -0.0f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 2e-4f

#include "vmath_complex_float_unary_ref_test_template.h"
