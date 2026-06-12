#include "../test_common.h"

extern void dsbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double *ab, int *ldab, double *q, int *ldq,
                    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz,
                    double *work, int *iwork, int *ifail, int *info);

#define LAPACK_SBEVX_REAL_FN dsbevx_
#define LAPACK_SBEVX_LABEL "dsbevx_"
#define LAPACK_SBEVX_REAL_TYPE double
#define LAPACK_SBEVX_VALUE(value) value
#define LAPACK_SBEVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "lapack_sbevx_real_test_template.h"
