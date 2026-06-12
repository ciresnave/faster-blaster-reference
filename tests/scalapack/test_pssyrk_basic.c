#include "../test_common.h"

extern void pssyrk(const char *uplo, const char *trans, int *n, int *k, float *alpha,
                   const float *a, int *ia, int *ja, int *desca, float *beta, float *c,
                   int *ic, int *jc, int *descc);

#define SCALAPACK_PSYRK_FN pssyrk
#define SCALAPACK_PSYRK_LABEL "pssyrk"
#define SCALAPACK_PSYRK_TYPE float
#define SCALAPACK_PSYRK_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYRK_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyrk_test_template.h"