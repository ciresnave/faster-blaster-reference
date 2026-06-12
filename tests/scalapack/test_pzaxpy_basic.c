extern void pzaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    double _Complex *y, int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PAXPY_FN pzaxpy_
#define SCALAPACK_PVECTOR_LABEL "pzaxpy"
#define SCALAPACK_PVECTOR_TYPE double _Complex
#define SCALAPACK_PSCALAR_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label)                                                           \
    do {                                                                                                               \
        double _Complex actual_value__ = (actual);                                                                     \
        double _Complex expected_value__ = (expected);                                                                 \
        ASSERT_EQ_DBL(creal(actual_value__), creal(expected_value__), 1.0e-12, (label));                               \
        ASSERT_EQ_DBL(cimag(actual_value__), cimag(expected_value__), 1.0e-12, (label));                               \
    } while (0)

#include "scalapack_paxpy_test_template.h"
