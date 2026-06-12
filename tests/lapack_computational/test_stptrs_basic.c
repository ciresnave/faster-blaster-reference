#include "../test_common.h"
#include <blas_reference.h>

#define TPTRS_LABEL "stptrs"
#define TPTRS_SCALAR_TYPE float
#define TPTRS_CALL stptrs_
#define TPTRS_ZERO 0.0F
#define TPTRS_ONE 1.0F
#define TPTRS_TWO 2.0F
#define TPTRS_FOUR 4.0F
#define TPTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tptrs_real_test_template.h"

int main(void) {
    TPTRS_RUN_REAL_TESTS();
    print_test_summary("stptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
