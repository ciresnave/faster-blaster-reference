extern void mkl_domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                                double *b, int ldb, int batch_size);

#define OMATCOPY_BATCH_FN mkl_domatcopy_batch
#define OMATCOPY_BATCH_LABEL "mkl_domatcopy_batch"
#define OMATCOPY_BATCH_TYPE double
#define OMATCOPY_BATCH_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy_batch_real_test_template.h"
