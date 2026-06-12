#include "../test_common.h"
#include <blas_reference.h>

#define TRTRS_LABEL "strtrs"
#define TRTRS_SCALAR_TYPE float
#define TRTRS_CALL strtrs_
#define TRTRS_ZERO 0.0F
#define TRTRS_ONE 1.0F
#define TRTRS_TWO 2.0F
#define TRTRS_THREE 3.0F
#define TRTRS_FOUR 4.0F
#define TRTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-6F, (label))

#include "trtrs_real_test_template.h"

int main(void) {
    TRTRS_RUN_REAL_TESTS();
    print_test_summary("strtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
