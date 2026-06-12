#include "../test_common.h"

extern double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work);
extern double pzlanhs_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                       double *rwork);

static void assert_pzlanhs_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANHS_FN pzlanhs_
#define SCALAPACK_PLANHS_DIRECT_FN zlanhs_
#define SCALAPACK_PLANHS_LABEL "pzlanhs"
#define SCALAPACK_PLANHS_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANHS_REAL_TYPE double
#define SCALAPACK_PLANHS_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PLANHS_ASSERT_EQ(actual, expected, label) assert_pzlanhs_eq((actual), (expected), (label))

#include "scalapack_planhs_test_template.h"