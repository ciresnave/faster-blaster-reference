#include "../test_common.h"

extern void pdsymv(const char *uplo, int *n, double *alpha, const double *a, int *ia, int *ja,
                   int *desca, const double *x, int *ix, int *jx, int *descx, int *incx,
                   double *beta, double *y, int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PSYMV_FN pdsymv
#define SCALAPACK_PSYMV_LABEL "pdsymv"
#define SCALAPACK_PSYMV_TYPE double
#define SCALAPACK_PSYMV_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYMV_ZERO() 0.0
#define SCALAPACK_PSYMV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psymv_test_template.h"