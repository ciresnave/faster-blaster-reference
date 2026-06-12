#include "../test_common.h"

extern void pssyr2k(const char *uplo, const char *trans, int *n, int *k, float *alpha,
                    const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb,
                    int *descb, float *beta, float *c, int *ic, int *jc, int *descc);

#define SCALAPACK_PSYR2K_FN pssyr2k
#define SCALAPACK_PSYR2K_LABEL "pssyr2k"
#define SCALAPACK_PSYR2K_TYPE float
#define SCALAPACK_PSYR2K_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYR2K_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psyr2k_test_template.h"