extern void mkl_dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab,
                                        int lda, int ldb, long long stride_ab, int batch_size);

#define IMATCOPY_BATCH_STRIDED_FN mkl_dimatcopy_batch_strided
#define IMATCOPY_BATCH_STRIDED_LABEL "mkl_dimatcopy_batch_strided"
#define IMATCOPY_BATCH_STRIDED_TYPE double
#define IMATCOPY_BATCH_STRIDED_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "imatcopy_batch_strided_real_test_template.h"
