#define VMATH_UNARY_EQUIV_LABEL "fb_vsinvcbrt"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsinvcbrt((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vinvcbrt((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 1.0f, 8.0f, 27.0f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"