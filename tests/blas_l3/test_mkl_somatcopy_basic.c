extern void mkl_somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, float *b,
                          int ldb);

#define OMATCOPY_FN mkl_somatcopy
#define OMATCOPY_LABEL "mkl_somatcopy"
#define OMATCOPY_TYPE float
#define OMATCOPY_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy_real_test_template.h"
