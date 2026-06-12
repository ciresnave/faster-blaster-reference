#include "../test_common.h"

extern void pcpbtrf_(const char *uplo, int *n, int *kd, float _Complex *ab, int *iab, int *jab, int *descab, int *info);

static void assert_pcpbtrf_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPBTRF_FN pcpbtrf_
#define SCALAPACK_PPBTRF_LABEL "pcpbtrf"
#define SCALAPACK_PPBTRF_TYPE float _Complex
#define SCALAPACK_PPBTRF_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPBTRF_ASSERT_EQ(actual, expected, label) assert_pcpbtrf_eq((actual), (expected), (label))

#include "scalapack_ppbtrf_test_template.h"