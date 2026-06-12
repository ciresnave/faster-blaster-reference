#include "../test_common.h"

extern void ssyevx_(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda, float *vl,
                    float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz,
                    float *work, int *lwork, int *iwork, int *ifail, int *info);
extern void pssyevx_(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia, int *ja,
                     int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz,
                     float *w, float *orfac, float *z, int *iz, int *jz, int *descz, float *work, int *lwork,
                     int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);

#define SCALAPACK_PSYEVX_FN pssyevx_
#define SCALAPACK_PSYEVX_DIRECT_FN ssyevx_
#define SCALAPACK_PSYEVX_LABEL "pssyevx"
#define SCALAPACK_PSYEVX_REAL_TYPE float
#define SCALAPACK_PSYEVX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyevx_real_test_template.h"