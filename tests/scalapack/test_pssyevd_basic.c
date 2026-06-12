#include "../test_common.h"

extern void ssyevd_(const char *jobz, const char *uplo, int *n, float *a, int *lda, float *w, float *work,
                    int *lwork, int *iwork, int *liwork, int *info);
extern void pssyevd_(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
                     float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork,
                     int *liwork, int *info);

#define SCALAPACK_PSYEVD_FN pssyevd_
#define SCALAPACK_PSYEVD_DIRECT_FN ssyevd_
#define SCALAPACK_PSYEVD_LABEL "pssyevd"
#define SCALAPACK_PSYEVD_REAL_TYPE float
#define SCALAPACK_PSYEVD_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyevd_real_test_template.h"