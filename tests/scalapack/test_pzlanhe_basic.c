#include "../test_common.h"

extern double zlanhe_(char *norm, char *uplo, int *n, double _Complex *a, int *lda, double *work);
extern double pzlanhe_(const char *norm, const char *uplo, int *n, const double _Complex *a, int *ia, int *ja,
                       int *desca, double *rwork);

static void assert_pzlanhe_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANHE_FN pzlanhe_
#define SCALAPACK_PLANHE_DIRECT_FN zlanhe_
#define SCALAPACK_PLANHE_LABEL "pzlanhe"
#define SCALAPACK_PLANHE_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANHE_REAL_TYPE double
#define SCALAPACK_PLANHE_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PLANHE_ASSERT_EQ(actual, expected, label) assert_pzlanhe_eq((actual), (expected), (label))

#include "scalapack_planhe_test_template.h"