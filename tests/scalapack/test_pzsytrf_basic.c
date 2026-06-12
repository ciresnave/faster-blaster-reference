#include "../test_common.h"

extern void pzsytrf_(const char *uplo, int *n, double _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *work, int *lwork, int *info);

static void assert_pzsytrf_eq(double _Complex actual, double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYTRF_FN pzsytrf_
#define SCALAPACK_PSYTRF_LABEL "pzsytrf"
#define SCALAPACK_PSYTRF_TYPE double _Complex
#define SCALAPACK_PSYTRF_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYTRF_ASSERT_EQ(actual, expected, label) assert_pzsytrf_eq((actual), (expected), (label))

#include "scalapack_psytrf_test_template.h"