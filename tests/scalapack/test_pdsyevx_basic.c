#include "../test_common.h"

extern void dsyevx_(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z,
                    int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);
extern void pdsyevx_(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia, int *ja,
                     int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz,
                     double *w, double *orfac, double *z, int *iz, int *jz, int *descz, double *work,
                     int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);

#define SCALAPACK_PSYEVX_FN pdsyevx_
#define SCALAPACK_PSYEVX_DIRECT_FN dsyevx_
#define SCALAPACK_PSYEVX_LABEL "pdsyevx"
#define SCALAPACK_PSYEVX_REAL_TYPE double
#define SCALAPACK_PSYEVX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyevx_real_test_template.h"