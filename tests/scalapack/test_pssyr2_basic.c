#include "../test_common.h"

extern void pssyr2(const char *uplo, int *n, float *alpha, const float *x, int *ix, int *jx,
                   int *descx, int *incx, const float *y, int *iy, int *jy, int *descy, int *incy,
                   float *a, int *ia, int *ja, int *desca);

#define SCALAPACK_PSYR2_FN pssyr2
#define SCALAPACK_PSYR2_LABEL "pssyr2"
#define SCALAPACK_PSYR2_TYPE float
#define SCALAPACK_PSYR2_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYR2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyr2_test_template.h"