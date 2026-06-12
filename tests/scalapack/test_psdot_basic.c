extern void psdot_(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx, const float *y, int *iy,
                   int *jy, int *descy, int *incy);

#define SCALAPACK_PDOT_FN psdot_
#define SCALAPACK_PDOT_LABEL "psdot"
#define SCALAPACK_PDOT_TYPE float
#define SCALAPACK_PDOT_VALUE(value) ((float)(value))
#define SCALAPACK_PDOT_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pdot_real_test_template.h"
