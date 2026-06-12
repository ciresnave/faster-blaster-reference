extern void mkl_simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb,
                                int batch_size);

#define IMATCOPY_BATCH_FN mkl_simatcopy_batch
#define IMATCOPY_BATCH_LABEL "mkl_simatcopy_batch"
#define IMATCOPY_BATCH_TYPE float
#define IMATCOPY_BATCH_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "imatcopy_batch_real_test_template.h"
