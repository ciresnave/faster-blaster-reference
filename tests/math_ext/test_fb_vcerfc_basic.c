#include "vmath_complex_special_ref_helpers.h"

#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vcerfc"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vcerfc((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) vmath_complex_ref_erfcf((VALUE))
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(-0.25f, 0.5f), csetf(0.75f, -0.25f), csetf(1.0f, 0.125f)
#define VMATH_COMPLEX_FLOAT_UNARY_SPECIAL_INPUTS csetf(NAN, 0.0f), csetf(0.25f, -0.0f), csetf(-0.75f, -0.0f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 2e-5f

#include "vmath_complex_float_unary_ref_test_template.h"
