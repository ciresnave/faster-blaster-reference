#include "../test_common.h"

extern void pstrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    float *alpha, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb,
                    int *descb);

#define SCALAPACK_PTRSM_FN pstrsm_
#define SCALAPACK_PTRSM_LABEL "pstrsm"
#define SCALAPACK_PTRSM_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PTRSM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_ptrsm_test_template.h"
