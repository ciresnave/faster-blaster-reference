#include "../test_common.h"

extern void dsbevd_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
                    double *work, int *lwork, int *iwork, int *liwork, int *info);

#define LAPACK_SBEVD_REAL_FN dsbevd_
#define LAPACK_SBEVD_LABEL "dsbevd_"
#define LAPACK_SBEVD_REAL_TYPE double
#define LAPACK_SBEVD_VALUE(value) value
#define LAPACK_SBEVD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-10, (label))

#include "lapack_sbevd_real_test_template.h"
