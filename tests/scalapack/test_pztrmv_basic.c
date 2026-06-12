#include "../test_common.h"

extern void pztrmv_(const char *uplo, const char *trans, const char *diag, int *n, const double _Complex *a,
                    int *ia, int *ja, int *desca, double _Complex *x, int *ix, int *jx, int *descx, int *incx);

static void assert_pztrmv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PTRMV_FN pztrmv_
#define SCALAPACK_PTRMV_LABEL "pztrmv"
#define SCALAPACK_PTRMV_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PTRMV_ASSERT_EQ(actual, expected, label) assert_pztrmv_eq((actual), (expected), (label))

#include "scalapack_ptrmv_test_template.h"
