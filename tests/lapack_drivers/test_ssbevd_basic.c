#include "../test_common.h"

extern void ssbevd_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz,
                    float *work, int *lwork, int *iwork, int *liwork, int *info);

#define LAPACK_SBEVD_REAL_FN ssbevd_
#define LAPACK_SBEVD_LABEL "ssbevd_"
#define LAPACK_SBEVD_REAL_TYPE float
#define LAPACK_SBEVD_VALUE(value) value##F
#define LAPACK_SBEVD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 3.0E-4F, (label))

#include "lapack_sbevd_real_test_template.h"
