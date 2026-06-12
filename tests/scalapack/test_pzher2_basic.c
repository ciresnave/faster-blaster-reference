#include "../test_common.h"

extern void pzher2_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx,
                    int *descx, int *incx, const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
                    double _Complex *a, int *ia, int *ja, int *desca);

static void assert_pzher2_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHER2_FN pzher2_
#define SCALAPACK_PHER2_LABEL "pzher2"
#define SCALAPACK_PHER2_TYPE double _Complex
#define SCALAPACK_PHER2_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHER2_REAL(value) creal(value)
#define SCALAPACK_PHER2_IMAG(value) cimag(value)
#define SCALAPACK_PHER2_CONJ(value) conj(value)
#define SCALAPACK_PHER2_ASSERT_EQ(actual, expected, label) assert_pzher2_eq((actual), (expected), (label))

#include "scalapack_pher2_test_template.h"
