#include "../test_common.h"
#include <blas_reference.h>

#define TPCON_LABEL "stpcon"
#define TPCON_SCALAR_TYPE float
#define TPCON_CALL stpcon_
#define TPCON_ZERO 0.0F
#define TPCON_ONE 1.0F
#define TPCON_FOUR 4.0F
#define TPCON_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tpcon_real_test_template.h"

int main(void) {
    TPCON_RUN_REAL_TESTS();
    print_test_summary("stpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
