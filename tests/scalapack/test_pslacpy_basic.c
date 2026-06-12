#include "../test_common.h"

extern void slacpy_(char *uplo, int *m, int *n, float *a, int *lda, float *b, int *ldb);
extern void pslacpy_(const char *uplo, int *m, int *n, const float *a, int *ia, int *ja, int *desca,
                     float *b, int *ib, int *jb, int *descb);

#define SCALAPACK_PLACPY_FN pslacpy_
#define SCALAPACK_PLACPY_DIRECT_FN slacpy_
#define SCALAPACK_PLACPY_LABEL "pslacpy"
#define SCALAPACK_PLACPY_TYPE float
#define SCALAPACK_PLACPY_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLACPY_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_placpy_test_template.h"