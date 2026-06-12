extern void psaxpy_(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy,
                    int *jy, int *descy, int *incy);

#define SCALAPACK_PAXPY_FN psaxpy_
#define SCALAPACK_PVECTOR_LABEL "psaxpy"
#define SCALAPACK_PVECTOR_TYPE float
#define SCALAPACK_PSCALAR_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_paxpy_test_template.h"
