extern void mkl_somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, const float *a,
                                        int lda, long long stridea, float *b, int ldb, long long strideb,
                                        int batch_size);

#define OMATCOPY_BATCH_STRIDED_FN mkl_somatcopy_batch_strided
#define OMATCOPY_BATCH_STRIDED_LABEL "mkl_somatcopy_batch_strided"
#define OMATCOPY_BATCH_STRIDED_TYPE float
#define OMATCOPY_BATCH_STRIDED_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy_batch_strided_real_test_template.h"
