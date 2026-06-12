extern void mkl_domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha, const double *a,
                         int lda, double beta, const double *b, int ldb, double *c, int ldc);

#define OMATADD_FN mkl_domatadd
#define OMATADD_LABEL "mkl_domatadd"
#define OMATADD_TYPE double
#define OMATADD_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatadd_real_test_template.h"
