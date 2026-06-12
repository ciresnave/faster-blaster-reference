#include "../test_common.h"

extern void psger(int *m, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx,
                  int *incx, const float *y, int *iy, int *jy, int *descy, int *incy, float *a,
                  int *ia, int *ja, int *desca);

#define SCALAPACK_PGER_FN psger
#define SCALAPACK_PGER_LABEL "psger"
#define SCALAPACK_PGER_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGER_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pger_test_template.h"