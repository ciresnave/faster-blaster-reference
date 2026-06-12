#include "../test_common.h"

extern void pcherk_(const char *uplo, const char *trans, int *n, int *k, float *alpha, const float _Complex *a, int *ia,
                    int *ja, int *desca, float *beta, float _Complex *c, int *ic, int *jc, int *descc);

static void assert_pcherk_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PHERK_FN pcherk_
#define SCALAPACK_PHERK_LABEL "pcherk"
#define SCALAPACK_PHERK_TYPE float _Complex
#define SCALAPACK_PHERK_REAL_TYPE float
#define SCALAPACK_PHERK_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHERK_REAL(value) crealf(value)
#define SCALAPACK_PHERK_IMAG(value) cimagf(value)
#define SCALAPACK_PHERK_CONJ(value) conjf(value)
#define SCALAPACK_PHERK_ASSERT_EQ(actual, expected, label) assert_pcherk_eq((actual), (expected), (label))

#include "scalapack_pherk_test_template.h"
