#include "../test_common.h"

extern void pssyr(const char *uplo, int *n, float *alpha, const float *x, int *ix, int *jx,
                  int *descx, int *incx, float *a, int *ia, int *ja, int *desca);

#define SCALAPACK_PSYR_FN pssyr
#define SCALAPACK_PSYR_LABEL "pssyr"
#define SCALAPACK_PSYR_TYPE float
#define SCALAPACK_PSYR_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyr_test_template.h"