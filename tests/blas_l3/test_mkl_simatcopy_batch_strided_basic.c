extern void mkl_simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                        int ldb, long long stride_ab, int batch_size);

#define IMATCOPY_BATCH_STRIDED_FN mkl_simatcopy_batch_strided
#define IMATCOPY_BATCH_STRIDED_LABEL "mkl_simatcopy_batch_strided"
#define IMATCOPY_BATCH_STRIDED_TYPE float
#define IMATCOPY_BATCH_STRIDED_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "imatcopy_batch_strided_real_test_template.h"
