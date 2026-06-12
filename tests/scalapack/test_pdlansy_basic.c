#include "../test_common.h"

extern double dlansy_(char *norm, char *uplo, int *n, double *a, int *lda, double *work);
extern double pdlansy_(const char *norm, const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
                       double *work);

static void assert_pdlansy_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANSY_FN pdlansy_
#define SCALAPACK_PLANSY_DIRECT_FN dlansy_
#define SCALAPACK_PLANSY_LABEL "pdlansy"
#define SCALAPACK_PLANSY_MATRIX_TYPE double
#define SCALAPACK_PLANSY_REAL_TYPE double
#define SCALAPACK_PLANSY_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLANSY_ASSERT_EQ(actual, expected, label) assert_pdlansy_eq((actual), (expected), (label))

#include "scalapack_plansy_test_template.h"