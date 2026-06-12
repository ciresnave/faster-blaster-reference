#include "../test_common.h"

extern void dorgqr_(int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *work, int *lwork, int *info);
extern void pdorgqr_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                     const double *tau, double *work, int *lwork, int *info);

#define SCALAPACK_PUNGQR_FN pdorgqr_
#define SCALAPACK_PUNGQR_DIRECT_FN dorgqr_
#define SCALAPACK_PUNGQR_LABEL "pdorgqr"
#define SCALAPACK_PUNGQR_VALUE_TYPE double
#define SCALAPACK_PUNGQR_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNGQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pungqr_test_template.h"