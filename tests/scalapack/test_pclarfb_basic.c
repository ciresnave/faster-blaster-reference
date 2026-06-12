#include "../test_common.h"

extern void clarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const float _Complex *v, const int *ldv,
                    const float _Complex *t, const int *ldt,
                    float _Complex *c, const int *ldc,
                    float _Complex *work, const int *ldwork);
extern void pclarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                     int *m, int *n, int *k,
                     const float _Complex *v, int *iv, int *jv, int *descv,
                     const float _Complex *t, int *it, int *jt, int *desct,
                     float _Complex *c, int *ic, int *jc, int *descc,
                     float _Complex *work, int *ldwork);

static void assert_pclarfb_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLARFB_FN pclarfb_
#define SCALAPACK_PLARFB_DIRECT_FN clarfb_
#define SCALAPACK_PLARFB_LABEL "pclarfb"
#define SCALAPACK_PLARFB_VALUE_TYPE float _Complex
#define SCALAPACK_PLARFB_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLARFB_ASSERT_EQ(actual, expected, label) \
    assert_pclarfb_eq((actual), (expected), (label))

#include "scalapack_plarfb_test_template.h"