#define VMATH_BINARY_EQUIV_LABEL "fb_vspow"
#define VMATH_BINARY_EQUIV_CALL(N, A, B, Y) fb_vspow((N), (A), (B), (Y))
#define VMATH_BINARY_EQUIV_REF_CALL(N, A, B, Y) fb_vpow((N), (A), (B), (Y))
#define VMATH_BINARY_EQUIV_INPUT_A 1.5f, 2.0f, 4.0f
#define VMATH_BINARY_EQUIV_INPUT_B 2.0f, 0.5f, 1.5f
#define VMATH_BINARY_EQUIV_TOL 1e-6f

#include "vmath_binary_equiv_test_template.h"