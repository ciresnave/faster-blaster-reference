#include "../test_common.h"

extern void pdsyr(const char *uplo, int *n, double *alpha, const double *x, int *ix, int *jx,
                  int *descx, int *incx, double *a, int *ia, int *ja, int *desca);

#define SCALAPACK_PSYR_FN pdsyr
#define SCALAPACK_PSYR_LABEL "pdsyr"
#define SCALAPACK_PSYR_TYPE double
#define SCALAPACK_PSYR_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyr_test_template.h"