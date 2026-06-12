#include "../test_common.h"

extern void ssygst_(int *itype, char *uplo, int *n, float *a, int *lda, const float *b, int *ldb, int *info);
extern void pssygst_(int *itype, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b,
                     int *ib, int *jb, int *descb, float *scale, int *info);

#define SCALAPACK_PSYGST_FN pssygst_
#define SCALAPACK_PSYGST_DIRECT_FN ssygst_
#define SCALAPACK_PSYGST_LABEL "pssygst"
#define SCALAPACK_PSYGST_TYPE float
#define SCALAPACK_PSYGST_REAL_TYPE float
#define SCALAPACK_PSYGST_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYGST_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PSYGST_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_psygst_test_template.h"