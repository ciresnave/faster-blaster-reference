#include "../test_common.h"

extern void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau,
                    double *work, int *lwork, int *info);
extern void pdgehrd_(int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca,
                     double *tau, double *work, int *lwork, int *info);

#define SCALAPACK_PGEHRD_FN pdgehrd_
#define SCALAPACK_PGEHRD_DIRECT_FN dgehrd_
#define SCALAPACK_PGEHRD_LABEL "pdgehrd"
#define SCALAPACK_PGEHRD_TYPE double
#define SCALAPACK_PGEHRD_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgehrd_test_template.h"