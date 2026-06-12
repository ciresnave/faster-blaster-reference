/* Test for ssycon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

#define SYCON_LABEL "ssycon"
#define SYCON_SCALAR_TYPE float
#define SYCON_CALL ssycon_
#define SYCON_ZERO 0.0F
#define SYCON_ONE 1.0F
#define SYCON_TWO 2.0F
#define SYCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "sycon_real_test_template.h"

int main(void) {
    srand(42);
    SYCON_RUN_REAL_TESTS();
    print_test_summary("ssycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
