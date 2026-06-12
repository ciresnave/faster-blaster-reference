extern void mkl_dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                int ldb, int batch_size);

#define IMATCOPY_BATCH_FN mkl_dimatcopy_batch
#define IMATCOPY_BATCH_LABEL "mkl_dimatcopy_batch"
#define IMATCOPY_BATCH_TYPE double
#define IMATCOPY_BATCH_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "imatcopy_batch_real_test_template.h"
