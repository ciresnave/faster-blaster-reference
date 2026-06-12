
#include "../test_common.h"
#include <blas_reference.h>

#define GESDD_LABEL "dgesdd"
#define GESDD_REAL_TYPE double
#define GESDD_CALL dgesdd_
#define GESDD_ASSERT_REAL_EQ(actual, expected, tol)                                                                    \
    ASSERT_EQ_DBL((actual), (expected), (tol), GESDD_LABEL " value mismatch")

#include "gesdd_real_test_template.h"

int main(void) {
    GESDD_RUN_REAL_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
