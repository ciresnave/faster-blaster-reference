#include "../test_common.h"

extern void pcher_(const char *uplo, int *n, float *alpha, const float _Complex *x, int *ix, int *jx, int *descx,
                   int *incx, float _Complex *a, int *ia, int *ja, int *desca);

static void assert_pcher_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PHER_FN pcher_
#define SCALAPACK_PHER_LABEL "pcher"
#define SCALAPACK_PHER_TYPE float _Complex
#define SCALAPACK_PHER_REAL_TYPE float
#define SCALAPACK_PHER_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHER_REAL(value) crealf(value)
#define SCALAPACK_PHER_IMAG(value) cimagf(value)
#define SCALAPACK_PHER_CONJ(value) conjf(value)
#define SCALAPACK_PHER_ASSERT_EQ(actual, expected, label) assert_pcher_eq((actual), (expected), (label))

#include "scalapack_pher_test_template.h"
