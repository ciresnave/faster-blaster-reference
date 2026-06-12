extern void mkl_somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                float *b, int ldb, int batch_size);

#define OMATCOPY_BATCH_FN mkl_somatcopy_batch
#define OMATCOPY_BATCH_LABEL "mkl_somatcopy_batch"
#define OMATCOPY_BATCH_TYPE float
#define OMATCOPY_BATCH_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy_batch_real_test_template.h"
