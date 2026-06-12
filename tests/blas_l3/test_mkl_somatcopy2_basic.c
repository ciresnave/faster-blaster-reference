extern void mkl_somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                           int stridea, float *b, int ldb, int strideb);

#define OMATCOPY2_FN mkl_somatcopy2
#define OMATCOPY2_LABEL "mkl_somatcopy2"
#define OMATCOPY2_TYPE float
#define OMATCOPY2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy2_real_test_template.h"
