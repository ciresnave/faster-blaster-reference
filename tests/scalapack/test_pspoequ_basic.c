#include "../test_common.h"

extern void pspoequ_(int *n, const float *a, int *ia, int *ja, int *desca,
                     float *s, float *scond, float *amax, int *info);

static void assert_pspoequ_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPOEQU_FN pspoequ_
#define SCALAPACK_PPOEQU_LABEL "pspoequ"
#define SCALAPACK_PPOEQU_TYPE float
#define SCALAPACK_PPOEQU_REAL_TYPE float
#define SCALAPACK_PPOEQU_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOEQU_REAL_VALUE(value) value##F
#define SCALAPACK_PPOEQU_ASSERT_EQ(actual, expected, label) assert_pspoequ_eq((actual), (expected), (label))
#define SCALAPACK_PPOEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_ppoequ_test_template.h"
