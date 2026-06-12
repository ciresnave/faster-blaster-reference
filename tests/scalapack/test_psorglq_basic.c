#include "../test_common.h"

extern void sorglq_(int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *work, int *lwork, int *info);
extern void psorglq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                     const float *tau, float *work, int *lwork, int *info);

static void assert_psorglq_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PUNGLQ_FN psorglq_
#define SCALAPACK_PUNGLQ_DIRECT_FN sorglq_
#define SCALAPACK_PUNGLQ_LABEL "psorglq"
#define SCALAPACK_PUNGLQ_VALUE_TYPE float
#define SCALAPACK_PUNGLQ_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNGLQ_ASSERT_EQ(actual, expected, label) assert_psorglq_eq((actual), (expected), (label))

#include "scalapack_punglq_test_template.h"