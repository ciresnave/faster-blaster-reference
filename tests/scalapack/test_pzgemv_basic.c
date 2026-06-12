#include "../test_common.h"

extern void pzgemv_(const char *trans, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *ia,
                    int *ja, int *desca, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void assert_pzgemv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGEMV_FN pzgemv_
#define SCALAPACK_PGEMV_LABEL "pzgemv"
#define SCALAPACK_PGEMV_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PGEMV_ASSERT_EQ(actual, expected, label) assert_pzgemv_eq((actual), (expected), (label))

#include "scalapack_pgemv_test_template.h"
