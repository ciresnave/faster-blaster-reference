#define VMATH_COMPLEX_FLOAT_BINARY_LABEL "fb_vcpow"
#define VMATH_COMPLEX_FLOAT_BINARY_CALL(N, A, B, Y) fb_vcpow((N), (A), (B), (Y))
#define VMATH_COMPLEX_FLOAT_BINARY_REF(A, B) cpowf((A), (B))
#define VMATH_COMPLEX_FLOAT_BINARY_INPUT_A csetf(1.5f, 0.5f), csetf(0.75f, -0.25f), csetf(-0.5f, 0.75f)
#define VMATH_COMPLEX_FLOAT_BINARY_INPUT_B csetf(0.5f, 0.0f), csetf(1.0f, -0.5f), csetf(2.0f, 0.25f)
#define VMATH_COMPLEX_FLOAT_BINARY_TOL 1e-5f

#include "vmath_complex_float_binary_ref_test_template.h"