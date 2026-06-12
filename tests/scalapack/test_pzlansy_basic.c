#include "../test_common.h"

extern double zlansy_(const char *norm, const char *uplo, const int *n, const double _Complex *a, const int *lda,
                      double *work);
extern double pzlansy_(const char *norm, const char *uplo, int *n, const double _Complex *a, int *ia, int *ja,
                       int *desca, double *rwork);

static void assert_pzlansy_eq(double actual, double expected, const char *context) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, context);
}

#define SCALAPACK_PLANSY_FN pzlansy_
#define SCALAPACK_PLANSY_DIRECT_FN zlansy_
#define SCALAPACK_PLANSY_LABEL "pzlansy"
#define SCALAPACK_PLANSY_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANSY_REAL_TYPE double
#define SCALAPACK_PLANSY_VALUE(re, im) ((double _Complex)((double)(re) + (double)(im) * _Complex_I))
#define SCALAPACK_PLANSY_ASSERT_EQ(actual, expected, context) assert_pzlansy_eq((actual), (expected), (context))

#include "scalapack_plansy_test_template.h"
