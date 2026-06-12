#define VMATH_COMPLEX_DOUBLE_BINARY_LABEL "fb_vzpow"
#define VMATH_COMPLEX_DOUBLE_BINARY_CALL(N, A, B, Y) fb_vzpow((N), (A), (B), (Y))
#define VMATH_COMPLEX_DOUBLE_BINARY_REF(A, B) cpow((A), (B))
#define VMATH_COMPLEX_DOUBLE_BINARY_INPUT_A cset(1.5, 0.5), cset(0.75, -0.25), cset(-0.5, 0.75)
#define VMATH_COMPLEX_DOUBLE_BINARY_INPUT_B cset(0.5, 0.0), cset(1.0, -0.5), cset(2.0, 0.25)
#define VMATH_COMPLEX_DOUBLE_BINARY_TOL 1e-12

#include "vmath_complex_double_binary_ref_test_template.h"