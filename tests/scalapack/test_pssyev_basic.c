#include "../test_common.h"

extern void ssyev_(const char *jobz, const char *uplo, int *n, float *a, int *lda, float *w, float *work,
                   int *lwork, int *info);
extern void pssyev_(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
                    float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *info);

#define SCALAPACK_PSYEV_FN pssyev_
#define SCALAPACK_PSYEV_DIRECT_FN ssyev_
#define SCALAPACK_PSYEV_LABEL "pssyev"
#define SCALAPACK_PSYEV_REAL_TYPE float
#define SCALAPACK_PSYEV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyev_real_test_template.h"