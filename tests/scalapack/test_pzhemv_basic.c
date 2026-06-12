#include "../test_common.h"

extern void pzhemv_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *a, int *ia, int *ja,
                    int *desca, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void assert_pzhemv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHEMV_FN pzhemv_
#define SCALAPACK_PHEMV_LABEL "pzhemv"
#define SCALAPACK_PHEMV_TYPE double _Complex
#define SCALAPACK_PHEMV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEMV_REAL(value) creal(value)
#define SCALAPACK_PHEMV_CONJ(value) conj(value)
#define SCALAPACK_PHEMV_ASSERT_EQ(actual, expected, label) assert_pzhemv_eq((actual), (expected), (label))

#include "scalapack_phemv_test_template.h"
