#include "../test_common.h"

extern void pdposv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb, int *info);

static void assert_pdposv_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPOSV_FN pdposv_
#define SCALAPACK_PPOSV_LABEL "pdposv"
#define SCALAPACK_PPOSV_TYPE double
#define SCALAPACK_PPOSV_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOSV_ASSERT_EQ(actual, expected, label) assert_pdposv_eq((actual), (expected), (label))

#include "scalapack_pposv_test_template.h"