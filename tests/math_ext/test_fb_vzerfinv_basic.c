#include "vmath_complex_special_ref_helpers.h"

#define VMATH_COMPLEX_DOUBLE_UNARY_LABEL "fb_vzerfinv"
#define VMATH_COMPLEX_DOUBLE_UNARY_CALL(N, X, Y) fb_vzerfinv((N), (X), (Y))
#define VMATH_COMPLEX_DOUBLE_UNARY_REF(VALUE) vmath_complex_ref_erfinv((VALUE))
#define VMATH_COMPLEX_DOUBLE_UNARY_INPUTS cset(0.10, 0.05), cset(-0.25, 0.10), cset(0.35, -0.05)
#define VMATH_COMPLEX_DOUBLE_UNARY_SPECIAL_INPUTS cset(0.0, 0.25), cset(0.25, 0.125), cset(-0.25, -0.125)
#define VMATH_COMPLEX_DOUBLE_UNARY_TOL 1e-10

#include "vmath_complex_double_unary_ref_test_template.h"
