#include "../test_common.h"

extern void pcsytrs_(const char *uplo, int *n, int *nrhs, float _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pcsytrs_eq(float _Complex actual, float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PSYTRS_FN pcsytrs_
#define SCALAPACK_PSYTRS_LABEL "pcsytrs"
#define SCALAPACK_PSYTRS_TYPE float _Complex
#define SCALAPACK_PSYTRS_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYTRS_ASSERT_EQ(actual, expected, label) assert_pcsytrs_eq((actual), (expected), (label))

#include "scalapack_psytrs_test_template.h"