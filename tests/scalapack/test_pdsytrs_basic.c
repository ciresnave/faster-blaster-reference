#include "../test_common.h"

extern void pdsytrs_(const char *uplo, int *n, int *nrhs, double *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     double *b, int *ib, int *jb, int *descb, int *info);

static void assert_pdsytrs_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PSYTRS_FN pdsytrs_
#define SCALAPACK_PSYTRS_LABEL "pdsytrs"
#define SCALAPACK_PSYTRS_TYPE double
#define SCALAPACK_PSYTRS_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYTRS_ASSERT_EQ(actual, expected, label) assert_pdsytrs_eq((actual), (expected), (label))

#include "scalapack_psytrs_test_template.h"