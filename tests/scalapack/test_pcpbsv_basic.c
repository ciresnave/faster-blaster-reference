#include "../test_common.h"

extern void pcpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab,
                    float _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pcpbsv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPBSV_FN pcpbsv_
#define SCALAPACK_PPBSV_LABEL "pcpbsv"
#define SCALAPACK_PPBSV_TYPE float _Complex
#define SCALAPACK_PPBSV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPBSV_ASSERT_EQ(actual, expected, label) assert_pcpbsv_eq((actual), (expected), (label))

#include "scalapack_ppbsv_test_template.h"