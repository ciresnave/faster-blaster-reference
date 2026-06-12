#include "../test_common.h"

extern void pstrsv_(const char *uplo, const char *trans, const char *diag, int *n, const float *a, int *ia,
                    int *ja, int *desca, float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PTRSV_FN pstrsv_
#define SCALAPACK_PTRSV_LABEL "pstrsv"
#define SCALAPACK_PTRSV_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PTRSV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_ptrsv_test_template.h"
