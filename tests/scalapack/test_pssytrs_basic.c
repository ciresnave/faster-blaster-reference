#include "../test_common.h"

extern void pssytrs_(const char *uplo, int *n, int *nrhs, float *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     float *b, int *ib, int *jb, int *descb, int *info);

static void assert_pssytrs_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PSYTRS_FN pssytrs_
#define SCALAPACK_PSYTRS_LABEL "pssytrs"
#define SCALAPACK_PSYTRS_TYPE float
#define SCALAPACK_PSYTRS_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYTRS_ASSERT_EQ(actual, expected, label) assert_pssytrs_eq((actual), (expected), (label))

#include "scalapack_psytrs_test_template.h"