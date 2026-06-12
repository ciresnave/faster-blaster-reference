#define VMATH_UNARY_EQUIV_LABEL "fb_vspow2o3"
#define VMATH_UNARY_EQUIV_CALL(N, X, Y) fb_vspow2o3((N), (X), (Y))
#define VMATH_UNARY_EQUIV_REF_CALL(N, X, Y) fb_vpow2o3((N), (X), (Y))
#define VMATH_UNARY_EQUIV_INPUTS 1.0f, 8.0f, 27.0f
#define VMATH_UNARY_EQUIV_TOL 1e-5f

#include "vmath_unary_equiv_test_template.h"