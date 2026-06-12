extern void mkl_domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                           int stridea, double *b, int ldb, int strideb);

#define OMATCOPY2_FN mkl_domatcopy2
#define OMATCOPY2_LABEL "mkl_domatcopy2"
#define OMATCOPY2_TYPE double
#define OMATCOPY2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy2_real_test_template.h"
