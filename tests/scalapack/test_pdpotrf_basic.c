#include "../test_common.h"

extern void pdpotrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);

static void assert_pdpotrf_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPOTRF_FN pdpotrf_
#define SCALAPACK_PPOTRF_LABEL "pdpotrf"
#define SCALAPACK_PPOTRF_TYPE double
#define SCALAPACK_PPOTRF_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOTRF_ASSERT_EQ(actual, expected, label) assert_pdpotrf_eq((actual), (expected), (label))

#include "scalapack_ppotrf_test_template.h"