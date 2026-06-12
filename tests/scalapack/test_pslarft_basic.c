#include "../test_common.h"

extern void slarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const float *v, const int *ldv,
                    const float *tau, float *t, const int *ldt);
extern void pslarft_(const char *direct, const char *storev, int *n, int *k,
                     const float *v, int *iv, int *jv, int *descv,
                     const float *tau, float *t, int *it, int *jt, int *desct);

static void assert_pslarft_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLARFT_FN pslarft_
#define SCALAPACK_PLARFT_DIRECT_FN slarft_
#define SCALAPACK_PLARFT_LABEL "pslarft"
#define SCALAPACK_PLARFT_VALUE_TYPE float
#define SCALAPACK_PLARFT_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLARFT_ASSERT_EQ(actual, expected, label) assert_pslarft_eq((actual), (expected), (label))

#include "scalapack_plarft_test_template.h"