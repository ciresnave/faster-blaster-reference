#include "../test_common.h"

extern void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *c, int *ldc, float *work, int *lwork, int *info);
extern void psormrq_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia,
                     int *ja, int *desca, const float *tau, float *c, int *ic, int *jc,
                     int *descc, float *work, int *lwork, int *info);

static void assert_psormrq_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PUNMRQ_FN psormrq_
#define SCALAPACK_PUNMRQ_DIRECT_FN sormrq_
#define SCALAPACK_PUNMRQ_LABEL "psormrq"
#define SCALAPACK_PUNMRQ_VALUE_TYPE float
#define SCALAPACK_PUNMRQ_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNMRQ_ASSERT_EQ(actual, expected, label) assert_psormrq_eq((actual), (expected), (label))

#include "scalapack_punmrq_test_template.h"