#include "../test_common.h"

extern double dlanhs_(char *norm, int *n, double *a, int *lda, double *work);
extern double pdlanhs_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *work);

static void assert_pdlanhs_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANHS_FN pdlanhs_
#define SCALAPACK_PLANHS_DIRECT_FN dlanhs_
#define SCALAPACK_PLANHS_LABEL "pdlanhs"
#define SCALAPACK_PLANHS_MATRIX_TYPE double
#define SCALAPACK_PLANHS_REAL_TYPE double
#define SCALAPACK_PLANHS_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLANHS_ASSERT_EQ(actual, expected, label) assert_pdlanhs_eq((actual), (expected), (label))

#include "scalapack_planhs_test_template.h"