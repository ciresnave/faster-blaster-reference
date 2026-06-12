#define VMATH_COMPLEX_FLOAT_UNARY_LABEL "fb_vcinvcbrt"
#define VMATH_COMPLEX_FLOAT_UNARY_CALL(N, X, Y) fb_vcinvcbrt((N), (X), (Y))
#define VMATH_COMPLEX_FLOAT_UNARY_REF(VALUE) (csetf(1.0f, 0.0f) / cpowf((VALUE), csetf(0.333333333333f, 0.0f)))
#define VMATH_COMPLEX_FLOAT_UNARY_INPUTS csetf(0.25f, -0.5f), csetf(-0.75f, 0.125f), csetf(0.5f, 0.5f)
#define VMATH_COMPLEX_FLOAT_UNARY_TOL 1e-5f

#include "vmath_complex_float_unary_ref_test_template.h"