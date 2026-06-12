#include "../test_common.h"

extern void pstrmv_(const char *uplo, const char *trans, const char *diag, int *n, const float *a, int *ia,
                    int *ja, int *desca, float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PTRMV_FN pstrmv_
#define SCALAPACK_PTRMV_LABEL "pstrmv"
#define SCALAPACK_PTRMV_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PTRMV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_ptrmv_test_template.h"
