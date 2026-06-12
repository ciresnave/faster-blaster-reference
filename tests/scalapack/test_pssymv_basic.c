#include "../test_common.h"

extern void pssymv(const char *uplo, int *n, float *alpha, const float *a, int *ia, int *ja,
                   int *desca, const float *x, int *ix, int *jx, int *descx, int *incx,
                   float *beta, float *y, int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PSYMV_FN pssymv
#define SCALAPACK_PSYMV_LABEL "pssymv"
#define SCALAPACK_PSYMV_TYPE float
#define SCALAPACK_PSYMV_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYMV_ZERO() 0.0f
#define SCALAPACK_PSYMV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psymv_test_template.h"