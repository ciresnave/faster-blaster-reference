#include "../test_common.h"

extern void pzsyr(const char *uplo, int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx,
                  int *descx, int *incx, double _Complex *a, int *ia, int *ja, int *desca);

static void assert_pzsyr_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYR_FN pzsyr
#define SCALAPACK_PSYR_LABEL "pzsyr"
#define SCALAPACK_PSYR_TYPE double _Complex
#define SCALAPACK_PSYR_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYR_ASSERT_EQ(actual, expected, label) assert_pzsyr_eq((actual), (expected), (label))

#include "scalapack_psyr_test_template.h"
