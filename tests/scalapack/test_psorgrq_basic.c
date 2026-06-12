#include "../test_common.h"

extern void sorgrq_(int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *work, int *lwork, int *info);
extern void psorgrq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                     const float *tau, float *work, int *lwork, int *info);

static void assert_psorgrq_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PUNGRQ_FN psorgrq_
#define SCALAPACK_PUNGRQ_DIRECT_FN sorgrq_
#define SCALAPACK_PUNGRQ_LABEL "psorgrq"
#define SCALAPACK_PUNGRQ_VALUE_TYPE float
#define SCALAPACK_PUNGRQ_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNGRQ_ASSERT_EQ(actual, expected, label) assert_psorgrq_eq((actual), (expected), (label))

#include "scalapack_pungrq_test_template.h"