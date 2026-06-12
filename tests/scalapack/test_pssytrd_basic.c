#include "../test_common.h"

extern void ssytrd_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work,
                    int *lwork, int *info);
extern void pssytrd_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float *tau, float *work, int *lwork, int *info);

#define SCALAPACK_PSYTRD_REAL_FN pssytrd_
#define SCALAPACK_PSYTRD_REAL_DIRECT_FN ssytrd_
#define SCALAPACK_PSYTRD_REAL_LABEL "pssytrd"
#define SCALAPACK_PSYTRD_REAL_TYPE float
#define SCALAPACK_PSYTRD_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PSYTRD_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psytrd_real_test_template.h"