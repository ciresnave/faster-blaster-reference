extern void dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb);

#define IMATCOPY_FN dimatcopy
#define IMATCOPY_LABEL "dimatcopy"
#define IMATCOPY_TYPE double
#define IMATCOPY_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "imatcopy_real_test_template.h"
