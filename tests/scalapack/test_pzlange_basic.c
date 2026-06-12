#include "../test_common.h"

extern double zlange_(char *norm, int *m, int *n, double _Complex *a, int *lda, double *work);
extern double pzlange_(const char *norm, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                       double *rwork);

static void assert_pzlange_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANGE_FN pzlange_
#define SCALAPACK_PLANGE_DIRECT_FN zlange_
#define SCALAPACK_PLANGE_LABEL "pzlange"
#define SCALAPACK_PLANGE_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANGE_REAL_TYPE double
#define SCALAPACK_PLANGE_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PLANGE_ASSERT_EQ(actual, expected, label) assert_pzlange_eq((actual), (expected), (label))

#include "scalapack_plange_test_template.h"