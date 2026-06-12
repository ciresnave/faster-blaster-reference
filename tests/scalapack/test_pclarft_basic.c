#include "../test_common.h"

extern void clarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const float _Complex *v, const int *ldv,
                    const float _Complex *tau, float _Complex *t, const int *ldt);
extern void pclarft_(const char *direct, const char *storev, int *n, int *k,
                     const float _Complex *v, int *iv, int *jv, int *descv,
                     const float _Complex *tau, float _Complex *t, int *it, int *jt, int *desct);

static void assert_pclarft_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLARFT_FN pclarft_
#define SCALAPACK_PLARFT_DIRECT_FN clarft_
#define SCALAPACK_PLARFT_LABEL "pclarft"
#define SCALAPACK_PLARFT_VALUE_TYPE float _Complex
#define SCALAPACK_PLARFT_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLARFT_ASSERT_EQ(actual, expected, label) \
    assert_pclarft_eq((actual), (expected), (label))

#include "scalapack_plarft_test_template.h"