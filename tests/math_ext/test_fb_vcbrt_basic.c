#define VMATH_UNARY_ALIAS_LABEL "fb_vcbrt"
#define VMATH_UNARY_ALIAS_CALL(N, X, Y) fb_vcbrt((N), (X), (Y))
#define VMATH_UNARY_TYPED_CALL(N, X, Y) fb_vscbrt((N), (X), (Y))
#define VMATH_UNARY_INPUTS 1.0f, 8.0f, 27.0f
#define VMATH_UNARY_TOL 1e-6f

#include "vmath_unary_alias_test_template.h"