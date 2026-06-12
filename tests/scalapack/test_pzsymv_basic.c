#include "../test_common.h"

extern void pzsymv(const char *uplo, int *n, double _Complex *alpha, const double _Complex *a, int *ia, int *ja,
                   int *desca, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                   double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void assert_pzsymv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYMV_FN pzsymv
#define SCALAPACK_PSYMV_LABEL "pzsymv"
#define SCALAPACK_PSYMV_TYPE double _Complex
#define SCALAPACK_PSYMV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYMV_ZERO() cset(0.0, 0.0)
#define SCALAPACK_PSYMV_ASSERT_EQ(actual, expected, label) assert_pzsymv_eq((actual), (expected), (label))

#include "scalapack_psymv_test_template.h"
