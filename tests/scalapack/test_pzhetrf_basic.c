#include "../test_common.h"

extern void pzhetrf_(const char *uplo, int *n, double _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *work, int *lwork, int *info);

static void assert_pzhetrf_eq(double _Complex actual, double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHETRF_FN pzhetrf_
#define SCALAPACK_PHETRF_LABEL "pzhetrf"
#define SCALAPACK_PHETRF_TYPE double _Complex
#define SCALAPACK_PHETRF_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHETRF_ASSERT_EQ(actual, expected, label) \
    assert_pzhetrf_eq((actual), (expected), (label))

#include "scalapack_phetrf_test_template.h"