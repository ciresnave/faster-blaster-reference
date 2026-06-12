#include "../test_common.h"

extern void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pcungqr_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcungqr_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PUNGQR_FN pcungqr_
#define SCALAPACK_PUNGQR_DIRECT_FN cungqr_
#define SCALAPACK_PUNGQR_LABEL "pcungqr"
#define SCALAPACK_PUNGQR_VALUE_TYPE float _Complex
#define SCALAPACK_PUNGQR_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PUNGQR_ASSERT_EQ(actual, expected, label) \
    assert_pcungqr_eq((actual), (expected), (label))

#include "scalapack_pungqr_test_template.h"
