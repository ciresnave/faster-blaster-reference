#include "../test_common.h"

extern void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond,
                    int *rank, float *work, int *lwork, int *info);
extern void psgelsy_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib,
                     int *jb, int *descb, int *jpvt, float *rcond, int *rank, float *work, int *lwork,
                     int *info);

#define SCALAPACK_PGELSY_REAL_FN psgelsy_
#define SCALAPACK_PGELSY_REAL_DIRECT_FN sgelsy_
#define SCALAPACK_PGELSY_REAL_LABEL "psgelsy"
#define SCALAPACK_PGELSY_REAL_TYPE float
#define SCALAPACK_PGELSY_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PGELSY_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pgelsy_real_test_template.h"