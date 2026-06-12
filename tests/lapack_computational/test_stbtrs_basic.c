#include "../test_common.h"
#include <blas_reference.h>

#define TBTRS_LABEL "stbtrs"
#define TBTRS_SCALAR_TYPE float
#define TBTRS_CALL stbtrs_
#define TBTRS_ZERO 0.0F
#define TBTRS_TWO 2.0F
#define TBTRS_FOUR 4.0F
#define TBTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tbtrs_real_test_template.h"

int main(void) {
    TBTRS_RUN_REAL_TESTS();
    print_test_summary("stbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
