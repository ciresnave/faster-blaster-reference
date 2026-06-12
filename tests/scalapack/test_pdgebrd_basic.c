#include "../test_common.h"

extern void dgebrd_(int *m, int *n, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                    double *work, int *lwork, int *info);
extern void pdgebrd_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double *tauq, double *taup, double *work, int *lwork, int *info);

#define SCALAPACK_PGEBRD_REAL_FN pdgebrd_
#define SCALAPACK_PGEBRD_REAL_DIRECT_FN dgebrd_
#define SCALAPACK_PGEBRD_REAL_LABEL "pdgebrd"
#define SCALAPACK_PGEBRD_REAL_TYPE double
#define SCALAPACK_PGEBRD_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PGEBRD_REAL_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgebrd_real_test_template.h"