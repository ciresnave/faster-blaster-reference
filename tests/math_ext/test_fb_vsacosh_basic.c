#define VMATH_UNARY_EQUIV_LABEL "fb_vsacosh"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vsacosh((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vacosh((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 1.0f, 1.5f, 3.0f
#define VMATH_UNARY_EQUIV_TOL 1e-6f

#include "vmath_unary_equiv_test_template.h"