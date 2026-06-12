extern void mkl_domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                        int lda, long long stridea, double *b, int ldb, long long strideb,
                                        int batch_size);

#define OMATCOPY_BATCH_STRIDED_FN mkl_domatcopy_batch_strided
#define OMATCOPY_BATCH_STRIDED_LABEL "mkl_domatcopy_batch_strided"
#define OMATCOPY_BATCH_STRIDED_TYPE double
#define OMATCOPY_BATCH_STRIDED_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy_batch_strided_real_test_template.h"
