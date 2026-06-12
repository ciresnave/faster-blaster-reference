#include "../test_common.h"

extern void pdsyr2(const char *uplo, int *n, double *alpha, const double *x, int *ix, int *jx,
                   int *descx, int *incx, const double *y, int *iy, int *jy, int *descy, int *incy,
                   double *a, int *ia, int *ja, int *desca);

#define SCALAPACK_PSYR2_FN pdsyr2
#define SCALAPACK_PSYR2_LABEL "pdsyr2"
#define SCALAPACK_PSYR2_TYPE double
#define SCALAPACK_PSYR2_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYR2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyr2_test_template.h"