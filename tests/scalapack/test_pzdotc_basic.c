extern void pzdotc_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    const double _Complex *y, int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PDOT_FN pzdotc_
#define SCALAPACK_PDOT_LABEL "pzdotc"
#define SCALAPACK_PDOT_TYPE double _Complex
#define SCALAPACK_PDOT_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PDOT_EXPECT_STRIDED cset(16.0, 73.0)
#define SCALAPACK_PDOT_EXPECT_DISTINCT cset(19.0, 19.0)
#define SCALAPACK_PDOT_EXPECT_OFFSET cset(-5.0, -30.0)
#define SCALAPACK_PDOT_ASSERT_EQ(actual, expected, label)                                                              \
    do {                                                                                                               \
        double _Complex actual_value__ = (actual);                                                                     \
        double _Complex expected_value__ = (expected);                                                                 \
        ASSERT_EQ_DBL(creal(actual_value__), creal(expected_value__), 1.0e-12, (label));                               \
        ASSERT_EQ_DBL(cimag(actual_value__), cimag(expected_value__), 1.0e-12, (label));                               \
    } while (0)

#include "scalapack_pdot_complex_single_test_template.h"
