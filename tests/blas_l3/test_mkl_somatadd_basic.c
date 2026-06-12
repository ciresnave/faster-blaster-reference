extern void mkl_somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a,
                         int lda, float beta, const float *b, int ldb, float *c, int ldc);

#define OMATADD_FN mkl_somatadd
#define OMATADD_LABEL "mkl_somatadd"
#define OMATADD_TYPE float
#define OMATADD_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatadd_real_test_template.h"
