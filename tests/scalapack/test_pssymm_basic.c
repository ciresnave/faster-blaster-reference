#include "../test_common.h"

extern void pssymm(const char *side, const char *uplo, int *m, int *n, float *alpha,
                   const float *a, int *ia, int *ja, int *desca, const float *b, int *ib,
                   int *jb, int *descb, float *beta, float *c, int *ic, int *jc, int *descc);

#define SCALAPACK_PSYMM_FN pssymm
#define SCALAPACK_PSYMM_LABEL "pssymm"
#define SCALAPACK_PSYMM_TYPE float
#define SCALAPACK_PSYMM_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYMM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psymm_test_template.h"