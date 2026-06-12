
extern void ssygv_(int *itype, const char *jobz, const char *uplo, int *n,
            float *a, int *lda, float *b, int *ldb,
            float *w, float *work, int *lwork, int *info);

#define LAPACK_SYGV_REAL_FN ssygv_
#define LAPACK_SYGV_LABEL "ssygv_"
#define LAPACK_SYGV_REAL_TYPE float
#define LAPACK_SYGV_VALUE(value) value##F
#define LAPACK_SYGV_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT(actual, expected, 5.0E-4F, label)

#include "lapack_sygv_real_test_template.h"
