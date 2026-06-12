extern void mkl_simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb);

#define IMATCOPY_FN mkl_simatcopy
#define IMATCOPY_LABEL "mkl_simatcopy"
#define IMATCOPY_TYPE float
#define IMATCOPY_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "imatcopy_real_test_template.h"
