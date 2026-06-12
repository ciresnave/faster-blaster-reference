
#include "../test_common.h"
#include <blas_reference.h>

#define GESDD_LABEL "sgesdd"
#define GESDD_REAL_TYPE float
#define GESDD_CALL sgesdd_
#define GESDD_ASSERT_REAL_EQ(actual, expected, tol)                                                                    \
    ASSERT_EQ_FLT((actual), (expected), (tol), GESDD_LABEL " value mismatch")

#include "gesdd_real_test_template.h"

int main(void) {
    GESDD_RUN_REAL_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
