#include "../test_common.h"

extern void sormlq_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *c, int *ldc, float *work, int *lwork, int *info);
extern void psormlq_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia,
                     int *ja, int *desca, const float *tau, float *c, int *ic, int *jc,
                     int *descc, float *work, int *lwork, int *info);

static void assert_psormlq_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PUNMLQ_FN psormlq_
#define SCALAPACK_PUNMLQ_DIRECT_FN sormlq_
#define SCALAPACK_PUNMLQ_LABEL "psormlq"
#define SCALAPACK_PUNMLQ_VALUE_TYPE float
#define SCALAPACK_PUNMLQ_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNMLQ_ASSERT_EQ(actual, expected, label) assert_psormlq_eq((actual), (expected), (label))

#include "scalapack_punmlq_test_template.h"