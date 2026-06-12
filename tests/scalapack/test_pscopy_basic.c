extern void pscopy_(int *n, const float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy,
                    int *descy, int *incy);

#define SCALAPACK_PCOPY_FN pscopy_
#define SCALAPACK_PVECTOR_LABEL "pscopy"
#define SCALAPACK_PVECTOR_TYPE float
#define SCALAPACK_PVECTOR_MAKE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pcopy_test_template.h"
