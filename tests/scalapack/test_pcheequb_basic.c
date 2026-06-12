#include "../test_common.h"

extern void pcheequb_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                      float *s, float *scond, float *amax, float _Complex *work, int *info);

static void assert_pcheequb_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PHEEQUB_FN pcheequb_
#define SCALAPACK_PHEEQUB_LABEL "pcheequb"
#define SCALAPACK_PHEEQUB_TYPE float _Complex
#define SCALAPACK_PHEEQUB_REAL_TYPE float
#define SCALAPACK_PHEEQUB_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEEQUB_REAL_VALUE(value) value##F
#define SCALAPACK_PHEEQUB_ASSERT_EQ(actual, expected, label) assert_pcheequb_eq((actual), (expected), (label))
#define SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pheequb_complex_test_template.h"