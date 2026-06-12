#include "../test_common.h"

extern void sgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup,
                    float *work, int *lwork, int *info);
extern void psgebrd_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float *tauq, float *taup, float *work, int *lwork, int *info);

#define SCALAPACK_PGEBRD_REAL_FN psgebrd_
#define SCALAPACK_PGEBRD_REAL_DIRECT_FN sgebrd_
#define SCALAPACK_PGEBRD_REAL_LABEL "psgebrd"
#define SCALAPACK_PGEBRD_REAL_TYPE float
#define SCALAPACK_PGEBRD_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PGEBRD_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pgebrd_real_test_template.h"