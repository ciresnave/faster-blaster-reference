#include "vmath_complex_special_ref_helpers.h"

#define VMATH_COMPLEX_DOUBLE_UNARY_LABEL "fb_vzerfc"
#define VMATH_COMPLEX_DOUBLE_UNARY_CALL(N, X, Y) fb_vzerfc((N), (X), (Y))
#define VMATH_COMPLEX_DOUBLE_UNARY_REF(VALUE) vmath_complex_ref_erfc((VALUE))
#define VMATH_COMPLEX_DOUBLE_UNARY_INPUTS cset(-0.25, 0.5), cset(0.75, -0.25), cset(1.0, 0.125)
#define VMATH_COMPLEX_DOUBLE_UNARY_SPECIAL_INPUTS cset(NAN, 0.0), cset(0.25, -0.0), cset(-0.75, -0.0)
#define VMATH_COMPLEX_DOUBLE_UNARY_TOL 1e-12

#include "vmath_complex_double_unary_ref_test_template.h"
