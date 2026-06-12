#include "../test_common.h"

extern void dsytrd_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work,
                    int *lwork, int *info);
extern void pdsytrd_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double *tau, double *work, int *lwork, int *info);

#define SCALAPACK_PSYTRD_REAL_FN pdsytrd_
#define SCALAPACK_PSYTRD_REAL_DIRECT_FN dsytrd_
#define SCALAPACK_PSYTRD_REAL_LABEL "pdsytrd"
#define SCALAPACK_PSYTRD_REAL_TYPE double
#define SCALAPACK_PSYTRD_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PSYTRD_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psytrd_real_test_template.h"