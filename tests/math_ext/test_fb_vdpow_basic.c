#define VMATH_DOUBLE_BINARY_LABEL "fb_vdpow"
#define VMATH_DOUBLE_BINARY_CALL(N, A, B, Y) fb_vdpow((N), (A), (B), (Y))
#define VMATH_DOUBLE_BINARY_REF(A, B) pow((A), (B))
#define VMATH_DOUBLE_BINARY_INPUT_A 1.5, 2.0, 4.0
#define VMATH_DOUBLE_BINARY_INPUT_B 2.0, 0.5, 1.5
#define VMATH_DOUBLE_BINARY_TOL 1e-12

#include "vmath_double_binary_ref_test_template.h"