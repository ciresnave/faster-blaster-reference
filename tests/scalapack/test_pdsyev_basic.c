#include "../test_common.h"

extern void dsyev_(const char *jobz, const char *uplo, int *n, double *a, int *lda, double *w, double *work,
                   int *lwork, int *info);
extern void pdsyev_(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
                    double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *info);

#define SCALAPACK_PSYEV_FN pdsyev_
#define SCALAPACK_PSYEV_DIRECT_FN dsyev_
#define SCALAPACK_PSYEV_LABEL "pdsyev"
#define SCALAPACK_PSYEV_REAL_TYPE double
#define SCALAPACK_PSYEV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyev_real_test_template.h"