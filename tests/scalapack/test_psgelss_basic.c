#include "../test_common.h"

extern void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond,
                    int *rank, float *work, int *lwork, int *info);
extern void psgelss_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib,
                     int *jb, int *descb, float *s, float *rcond, int *rank, float *work, int *lwork,
                     int *info);

#define SCALAPACK_PGELSS_REAL_FN psgelss_
#define SCALAPACK_PGELSS_REAL_DIRECT_FN sgelss_
#define SCALAPACK_PGELSS_REAL_LABEL "psgelss"
#define SCALAPACK_PGELSS_REAL_TYPE float
#define SCALAPACK_PGELSS_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PGELSS_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pgelss_real_test_template.h"