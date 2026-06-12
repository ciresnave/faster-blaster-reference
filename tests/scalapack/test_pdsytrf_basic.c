#include "../test_common.h"

extern void pdsytrf_(const char *uplo, int *n, double *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     double *work, int *lwork, int *info);

static void assert_pdsytrf_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PSYTRF_FN pdsytrf_
#define SCALAPACK_PSYTRF_LABEL "pdsytrf"
#define SCALAPACK_PSYTRF_TYPE double
#define SCALAPACK_PSYTRF_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYTRF_ASSERT_EQ(actual, expected, label) assert_pdsytrf_eq((actual), (expected), (label))

#include "scalapack_psytrf_test_template.h"