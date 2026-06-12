#include "../test_common.h"

extern void pztrsv_(const char *uplo, const char *trans, const char *diag, int *n, const double _Complex *a,
                    int *ia, int *ja, int *desca, double _Complex *x, int *ix, int *jx, int *descx, int *incx);

static void assert_pztrsv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PTRSV_FN pztrsv_
#define SCALAPACK_PTRSV_LABEL "pztrsv"
#define SCALAPACK_PTRSV_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PTRSV_ASSERT_EQ(actual, expected, label) assert_pztrsv_eq((actual), (expected), (label))

#include "scalapack_ptrsv_test_template.h"
