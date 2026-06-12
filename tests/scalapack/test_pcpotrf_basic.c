#include "../test_common.h"

extern void pcpotrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);

static void assert_pcpotrf_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPOTRF_FN pcpotrf_
#define SCALAPACK_PPOTRF_LABEL "pcpotrf"
#define SCALAPACK_PPOTRF_TYPE float _Complex
#define SCALAPACK_PPOTRF_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPOTRF_ASSERT_EQ(actual, expected, label) assert_pcpotrf_eq((actual), (expected), (label))

#include "scalapack_ppotrf_test_template.h"