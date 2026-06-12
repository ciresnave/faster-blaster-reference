#define VMATH_DOUBLE_UNARY_LABEL "fb_vdcbrt"
#define VMATH_DOUBLE_UNARY_CALL(N, X, Y) fb_vdcbrt((N), (X), (Y))
#define VMATH_DOUBLE_UNARY_REF(VALUE) cbrt((VALUE))
#define VMATH_DOUBLE_UNARY_INPUTS 1.0, 8.0, 27.0
#define VMATH_DOUBLE_UNARY_TOL 1e-12

#include "vmath_double_unary_ref_test_template.h"