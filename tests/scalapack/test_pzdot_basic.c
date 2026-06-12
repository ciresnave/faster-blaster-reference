extern void pzdotu_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    const double _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pzdotc_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    const double _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void pzdot(int *n, double _Complex *dotu, double _Complex *dotc, const double _Complex *x, int *ix, int *jx,
                  int *descx, int *incx, const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzdotu_(n, dotu, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
    pzdotc_(n, dotc, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

#define SCALAPACK_PDOTU_FN pzdotu_
#define SCALAPACK_PDOTC_FN pzdotc_
#define SCALAPACK_PDOT_ALIAS_FN pzdot
#define SCALAPACK_PDOT_LABEL "pzdot"
#define SCALAPACK_PDOT_TYPE double _Complex
#define SCALAPACK_PDOT_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PDOT_EXPECT_DOTU_STRIDED cset(50.0, 55.0)
#define SCALAPACK_PDOT_EXPECT_DOTC_STRIDED cset(16.0, 73.0)
#define SCALAPACK_PDOT_EXPECT_DOTU_DISTINCT cset(11.0, -9.0)
#define SCALAPACK_PDOT_EXPECT_DOTC_DISTINCT cset(19.0, 19.0)
#define SCALAPACK_PDOT_EXPECT_DOTU_OFFSET cset(-5.0, 12.0)
#define SCALAPACK_PDOT_EXPECT_DOTC_OFFSET cset(-5.0, -30.0)
#define SCALAPACK_PDOT_ASSERT_EQ(actual, expected, label)                                                              \
    do {                                                                                                               \
        double _Complex actual_value__ = (actual);                                                                     \
        double _Complex expected_value__ = (expected);                                                                 \
        ASSERT_EQ_DBL(creal(actual_value__), creal(expected_value__), 1.0e-12, (label));                               \
        ASSERT_EQ_DBL(cimag(actual_value__), cimag(expected_value__), 1.0e-12, (label));                               \
    } while (0)

#include "scalapack_pdot_complex_dual_test_template.h"
