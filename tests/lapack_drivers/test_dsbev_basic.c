#include "../test_common.h"

extern void dsbev_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
                   double *work, int *info);

#define LAPACK_SBEV_REAL_FN dsbev_
#define LAPACK_SBEV_LABEL "dsbev_"
#define LAPACK_SBEV_REAL_TYPE double
#define LAPACK_SBEV_VALUE(value) value
#define LAPACK_SBEV_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-10, (label))

#include "lapack_sbev_real_test_template.h"
