#include "../test_common.h"

extern void pchetrf_(const char *uplo, int *n, float _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *work, int *lwork, int *info);

static void assert_pchetrf_eq(float _Complex actual, float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PHETRF_FN pchetrf_
#define SCALAPACK_PHETRF_LABEL "pchetrf"
#define SCALAPACK_PHETRF_TYPE float _Complex
#define SCALAPACK_PHETRF_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHETRF_ASSERT_EQ(actual, expected, label) \
    assert_pchetrf_eq((actual), (expected), (label))

#include "scalapack_phetrf_test_template.h"