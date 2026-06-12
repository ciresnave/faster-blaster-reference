#include "../test_common.h"

extern void slarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const float *v, const int *ldv,
                    const float *t, const int *ldt,
                    float *c, const int *ldc,
                    float *work, const int *ldwork);
extern void pslarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                     int *m, int *n, int *k,
                     const float *v, int *iv, int *jv, int *descv,
                     const float *t, int *it, int *jt, int *desct,
                     float *c, int *ic, int *jc, int *descc,
                     float *work, int *ldwork);

static void assert_pslarfb_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLARFB_FN pslarfb_
#define SCALAPACK_PLARFB_DIRECT_FN slarfb_
#define SCALAPACK_PLARFB_LABEL "pslarfb"
#define SCALAPACK_PLARFB_VALUE_TYPE float
#define SCALAPACK_PLARFB_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLARFB_ASSERT_EQ(actual, expected, label) assert_pslarfb_eq((actual), (expected), (label))

#include "scalapack_plarfb_test_template.h"