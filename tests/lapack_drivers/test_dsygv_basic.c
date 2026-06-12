
extern void dsygv_(int *itype, const char *jobz, const char *uplo, int *n,
            double *a, int *lda, double *b, int *ldb,
            double *w, double *work, int *lwork, int *info);

#define LAPACK_SYGV_REAL_FN dsygv_
#define LAPACK_SYGV_LABEL "dsygv_"
#define LAPACK_SYGV_REAL_TYPE double
#define LAPACK_SYGV_VALUE(value) value
#define LAPACK_SYGV_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL(actual, expected, 5.0E-10, label)

#include "lapack_sygv_real_test_template.h"
