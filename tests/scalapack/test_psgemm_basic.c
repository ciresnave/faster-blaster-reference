#include "../test_common.h"

extern void psgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float *alpha,
                    const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb,
                    float *beta, float *c, int *ic, int *jc, int *descc);

#define SCALAPACK_PGEMM_FN psgemm_
#define SCALAPACK_PGEMM_LABEL "psgemm"
#define SCALAPACK_PGEMM_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGEMM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pgemm_test_template.h"
