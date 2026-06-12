#include "../test_common.h"

extern void pdtrmv_(const char *uplo, const char *trans, const char *diag, int *n, const double *a, int *ia,
                    int *ja, int *desca, double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PTRMV_FN pdtrmv_
#define SCALAPACK_PTRMV_LABEL "pdtrmv"
#define SCALAPACK_PTRMV_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PTRMV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_ptrmv_test_template.h"
