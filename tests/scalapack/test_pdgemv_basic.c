#include "../test_common.h"

extern void pdgemv_(const char *trans, int *m, int *n, double *alpha, const double *a, int *ia, int *ja,
                    int *desca, const double *x, int *ix, int *jx, int *descx, int *incx, double *beta,
                    double *y, int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PGEMV_FN pdgemv_
#define SCALAPACK_PGEMV_LABEL "pdgemv"
#define SCALAPACK_PGEMV_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGEMV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgemv_test_template.h"
