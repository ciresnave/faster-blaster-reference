extern void pcdotc_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    const float _Complex *y, int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PDOT_FN pcdotc_
#define SCALAPACK_PDOT_LABEL "pcdotc"
#define SCALAPACK_PDOT_TYPE float _Complex
#define SCALAPACK_PDOT_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PDOT_EXPECT_STRIDED csetf(16.0F, 73.0F)
#define SCALAPACK_PDOT_EXPECT_DISTINCT csetf(19.0F, 19.0F)
#define SCALAPACK_PDOT_EXPECT_OFFSET csetf(-5.0F, -30.0F)
#define SCALAPACK_PDOT_ASSERT_EQ(actual, expected, label)                                                              \
    do {                                                                                                               \
        float _Complex actual_value__ = (actual);                                                                      \
        float _Complex expected_value__ = (expected);                                                                  \
        ASSERT_EQ_FLT(crealf(actual_value__), crealf(expected_value__), 1.0e-5F, (label));                             \
        ASSERT_EQ_FLT(cimagf(actual_value__), cimagf(expected_value__), 1.0e-5F, (label));                             \
    } while (0)

#include "scalapack_pdot_complex_single_test_template.h"
