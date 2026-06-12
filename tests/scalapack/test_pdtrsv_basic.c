#include "../test_common.h"

extern void pdtrsv_(const char *uplo, const char *trans, const char *diag, int *n, const double *a, int *ia,
                    int *ja, int *desca, double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PTRSV_FN pdtrsv_
#define SCALAPACK_PTRSV_LABEL "pdtrsv"
#define SCALAPACK_PTRSV_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PTRSV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_ptrsv_test_template.h"
