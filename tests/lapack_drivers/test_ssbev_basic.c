#include "../test_common.h"

extern void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz,
                   float *work, int *info);

#define LAPACK_SBEV_REAL_FN ssbev_
#define LAPACK_SBEV_LABEL "ssbev_"
#define LAPACK_SBEV_REAL_TYPE float
#define LAPACK_SBEV_VALUE(value) value##F
#define LAPACK_SBEV_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 3.0E-4F, (label))

#include "lapack_sbev_real_test_template.h"
