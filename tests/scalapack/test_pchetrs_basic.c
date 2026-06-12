#include "../test_common.h"

extern void pchetrs_(const char *uplo, int *n, int *nrhs, float _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *b, int *ib, int *jb, int *descb,
                     int *info);

static void assert_pchetrs_eq(float _Complex actual, float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PHETRS_FN pchetrs_
#define SCALAPACK_PHETRS_LABEL "pchetrs"
#define SCALAPACK_PHETRS_TYPE float _Complex
#define SCALAPACK_PHETRS_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHETRS_ASSERT_EQ(actual, expected, label) \
    assert_pchetrs_eq((actual), (expected), (label))

#include "scalapack_phetrs_test_template.h"