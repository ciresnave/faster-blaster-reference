#include "../test_common.h"

extern double dlantr_(char *norm, char *uplo, char *diag, int *m, int *n, double *a, int *lda, double *work);
extern double pdlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const double *a,
                       int *ia, int *ja, int *desca, double *work);

static void assert_pdlantr_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANTR_FN pdlantr_
#define SCALAPACK_PLANTR_DIRECT_FN dlantr_
#define SCALAPACK_PLANTR_LABEL "pdlantr"
#define SCALAPACK_PLANTR_MATRIX_TYPE double
#define SCALAPACK_PLANTR_REAL_TYPE double
#define SCALAPACK_PLANTR_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLANTR_ASSERT_EQ(actual, expected, label) assert_pdlantr_eq((actual), (expected), (label))

#include "scalapack_plantr_test_template.h"