#include "../test_common.h"

extern double dlange_(char *norm, int *m, int *n, double *a, int *lda, double *work);
extern double pdlange_(const char *norm, int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                       double *work);

static void assert_pdlange_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANGE_FN pdlange_
#define SCALAPACK_PLANGE_DIRECT_FN dlange_
#define SCALAPACK_PLANGE_LABEL "pdlange"
#define SCALAPACK_PLANGE_MATRIX_TYPE double
#define SCALAPACK_PLANGE_REAL_TYPE double
#define SCALAPACK_PLANGE_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLANGE_ASSERT_EQ(actual, expected, label) assert_pdlange_eq((actual), (expected), (label))

#include "scalapack_plange_test_template.h"