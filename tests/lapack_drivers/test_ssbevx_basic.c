#include "../test_common.h"

extern void ssbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float *ab, int *ldab, float *q, int *ldq,
                    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz,
                    float *work, int *iwork, int *ifail, int *info);

#define LAPACK_SBEVX_REAL_FN ssbevx_
#define LAPACK_SBEVX_LABEL "ssbevx_"
#define LAPACK_SBEVX_REAL_TYPE float
#define LAPACK_SBEVX_VALUE(value) value##F
#define LAPACK_SBEVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 3.0E-4F, (label))

#include "lapack_sbevx_real_test_template.h"
