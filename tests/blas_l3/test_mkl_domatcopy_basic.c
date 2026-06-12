extern void mkl_domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                          double *b, int ldb);

#define OMATCOPY_FN mkl_domatcopy
#define OMATCOPY_LABEL "mkl_domatcopy"
#define OMATCOPY_TYPE double
#define OMATCOPY_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy_real_test_template.h"
