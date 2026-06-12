#include "../test_common.h"

extern void pcpotrs_(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pcpotrs_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPOTRS_FN pcpotrs_
#define SCALAPACK_PPOTRS_LABEL "pcpotrs"
#define SCALAPACK_PPOTRS_TYPE float _Complex
#define SCALAPACK_PPOTRS_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPOTRS_ASSERT_EQ(actual, expected, label) assert_pcpotrs_eq((actual), (expected), (label))

#include "scalapack_ppotrs_test_template.h"