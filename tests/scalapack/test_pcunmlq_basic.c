#include "../test_common.h"

extern void cunmlq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);
extern void pcunmlq_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia,
                     int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                     int *descc, float _Complex *work, int *lwork, int *info);

static void assert_pcunmlq_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PUNMLQ_FN pcunmlq_
#define SCALAPACK_PUNMLQ_DIRECT_FN cunmlq_
#define SCALAPACK_PUNMLQ_LABEL "pcunmlq"
#define SCALAPACK_PUNMLQ_VALUE_TYPE float _Complex
#define SCALAPACK_PUNMLQ_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PUNMLQ_ASSERT_EQ(actual, expected, label) \
    assert_pcunmlq_eq((actual), (expected), (label))

#include "scalapack_punmlq_test_template.h"
