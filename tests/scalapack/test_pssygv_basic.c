#include "../test_common.h"

extern void ssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                   float *w, float *work, int *lwork, int *info);
extern void pssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja,
                    int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *work, int *lwork,
                    int *info);

#define SCALAPACK_PSYGV_REAL_FN pssygv_
#define SCALAPACK_PSYGV_REAL_DIRECT_FN ssygv_
#define SCALAPACK_PSYGV_REAL_LABEL "pssygv"
#define SCALAPACK_PSYGV_REAL_TYPE float
#define SCALAPACK_PSYGV_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psygv_real_test_template.h"