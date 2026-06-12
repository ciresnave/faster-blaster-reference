#define VMATH_BINARY_ALIAS_LABEL "fb_vpow"
#define VMATH_BINARY_ALIAS_CALL(N, A, B, Y) fb_vpow((N), (A), (B), (Y))
#define VMATH_BINARY_TYPED_CALL(N, A, B, Y) fb_vspow((N), (A), (B), (Y))
#define VMATH_BINARY_INPUT_A 1.5f, 2.0f, 4.0f
#define VMATH_BINARY_INPUT_B 2.0f, 0.5f, 1.5f
#define VMATH_BINARY_TOL 1e-6f

#include "vmath_binary_alias_test_template.h"