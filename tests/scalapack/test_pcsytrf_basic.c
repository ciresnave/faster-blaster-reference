#include "../test_common.h"

extern void pcsytrf_(const char *uplo, int *n, float _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *work, int *lwork, int *info);

static void assert_pcsytrf_eq(float _Complex actual, float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PSYTRF_FN pcsytrf_
#define SCALAPACK_PSYTRF_LABEL "pcsytrf"
#define SCALAPACK_PSYTRF_TYPE float _Complex
#define SCALAPACK_PSYTRF_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYTRF_ASSERT_EQ(actual, expected, label) assert_pcsytrf_eq((actual), (expected), (label))

#include "scalapack_psytrf_test_template.h"