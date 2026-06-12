#include "../test_common.h"

extern void pdger(int *m, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx,
                  int *incx, const double *y, int *iy, int *jy, int *descy, int *incy, double *a,
                  int *ia, int *ja, int *desca);

#define SCALAPACK_PGER_FN pdger
#define SCALAPACK_PGER_LABEL "pdger"
#define SCALAPACK_PGER_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGER_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pger_test_template.h"