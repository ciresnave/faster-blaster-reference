#include "../test_common.h"

extern void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pcungrq_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcungrq_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PUNGRQ_FN pcungrq_
#define SCALAPACK_PUNGRQ_DIRECT_FN cungrq_
#define SCALAPACK_PUNGRQ_LABEL "pcungrq"
#define SCALAPACK_PUNGRQ_VALUE_TYPE float _Complex
#define SCALAPACK_PUNGRQ_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PUNGRQ_ASSERT_EQ(actual, expected, label) \
    assert_pcungrq_eq((actual), (expected), (label))

#include "scalapack_pungrq_test_template.h"
