#include "../test_common.h"

extern void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);
extern void pcunmrq_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia,
                     int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                     int *descc, float _Complex *work, int *lwork, int *info);

static void assert_pcunmrq_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PUNMRQ_FN pcunmrq_
#define SCALAPACK_PUNMRQ_DIRECT_FN cunmrq_
#define SCALAPACK_PUNMRQ_LABEL "pcunmrq"
#define SCALAPACK_PUNMRQ_VALUE_TYPE float _Complex
#define SCALAPACK_PUNMRQ_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PUNMRQ_ASSERT_EQ(actual, expected, label) \
    assert_pcunmrq_eq((actual), (expected), (label))

#include "scalapack_punmrq_test_template.h"
