#include "../test_common.h"

extern double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                      const double _Complex *a, const int *lda, double *work);
extern double pzlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n,
                       const double _Complex *a, int *ia, int *ja, int *desca, double *rwork);

static void assert_pzlantr_eq(double actual, double expected, const char *context) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, context);
}

#define SCALAPACK_PLANTR_FN pzlantr_
#define SCALAPACK_PLANTR_DIRECT_FN zlantr_
#define SCALAPACK_PLANTR_LABEL "pzlantr"
#define SCALAPACK_PLANTR_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANTR_REAL_TYPE double
#define SCALAPACK_PLANTR_VALUE(re, im) ((double _Complex)((double)(re) + (double)(im) * _Complex_I))
#define SCALAPACK_PLANTR_ASSERT_EQ(actual, expected, context) assert_pzlantr_eq((actual), (expected), (context))

#include "scalapack_plantr_test_template.h"
