#include "../test_common.h"

extern void psgemv_(const char *trans, int *m, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca,
                    const float *x, int *ix, int *jx, int *descx, int *incx, float *beta, float *y, int *iy,
                    int *jy, int *descy, int *incy);

#define SCALAPACK_PGEMV_FN psgemv_
#define SCALAPACK_PGEMV_LABEL "psgemv"
#define SCALAPACK_PGEMV_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGEMV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pgemv_test_template.h"
