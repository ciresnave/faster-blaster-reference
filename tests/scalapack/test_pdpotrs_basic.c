#include "../test_common.h"

extern void pdpotrs_(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca,
                     double *b, int *ib, int *jb, int *descb, int *info);

static void assert_pdpotrs_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPOTRS_FN pdpotrs_
#define SCALAPACK_PPOTRS_LABEL "pdpotrs"
#define SCALAPACK_PPOTRS_TYPE double
#define SCALAPACK_PPOTRS_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOTRS_ASSERT_EQ(actual, expected, label) assert_pdpotrs_eq((actual), (expected), (label))

#include "scalapack_ppotrs_test_template.h"