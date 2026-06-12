#include "../test_common.h"

extern void pcpoequ_(int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                     float *s, float *scond, float *amax, int *info);

static void assert_pcpoequ_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPOEQU_FN pcpoequ_
#define SCALAPACK_PPOEQU_LABEL "pcpoequ"
#define SCALAPACK_PPOEQU_TYPE float _Complex
#define SCALAPACK_PPOEQU_REAL_TYPE float
#define SCALAPACK_PPOEQU_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPOEQU_REAL_VALUE(value) value##F
#define SCALAPACK_PPOEQU_ASSERT_EQ(actual, expected, label) assert_pcpoequ_eq((actual), (expected), (label))
#define SCALAPACK_PPOEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_ppoequ_test_template.h"
