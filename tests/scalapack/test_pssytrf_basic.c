#include "../test_common.h"

extern void pssytrf_(const char *uplo, int *n, float *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     float *work, int *lwork, int *info);

static void assert_pssytrf_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PSYTRF_FN pssytrf_
#define SCALAPACK_PSYTRF_LABEL "pssytrf"
#define SCALAPACK_PSYTRF_TYPE float
#define SCALAPACK_PSYTRF_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYTRF_ASSERT_EQ(actual, expected, label) assert_pssytrf_eq((actual), (expected), (label))

#include "scalapack_psytrf_test_template.h"