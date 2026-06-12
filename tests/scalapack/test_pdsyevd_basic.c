#include "../test_common.h"

extern void dsyevd_(const char *jobz, const char *uplo, int *n, double *a, int *lda, double *w, double *work,
                    int *lwork, int *iwork, int *liwork, int *info);
extern void pdsyevd_(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
                     double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork,
                     int *liwork, int *info);

#define SCALAPACK_PSYEVD_FN pdsyevd_
#define SCALAPACK_PSYEVD_DIRECT_FN dsyevd_
#define SCALAPACK_PSYEVD_LABEL "pdsyevd"
#define SCALAPACK_PSYEVD_REAL_TYPE double
#define SCALAPACK_PSYEVD_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyevd_real_test_template.h"