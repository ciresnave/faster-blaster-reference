#define VMATH_COMPLEX_DOUBLE_UNARY_LABEL "fb_vzinvcbrt"
#define VMATH_COMPLEX_DOUBLE_UNARY_CALL(N, X, Y) fb_vzinvcbrt((N), (X), (Y))
#define VMATH_COMPLEX_DOUBLE_UNARY_REF(VALUE) (cset(1.0, 0.0) / cpow((VALUE), cset(0.3333333333333333, 0.0)))
#define VMATH_COMPLEX_DOUBLE_UNARY_INPUTS cset(0.25, -0.5), cset(-0.75, 0.125), cset(0.5, 0.5)
#define VMATH_COMPLEX_DOUBLE_UNARY_TOL 1e-12

#include "vmath_complex_double_unary_ref_test_template.h"