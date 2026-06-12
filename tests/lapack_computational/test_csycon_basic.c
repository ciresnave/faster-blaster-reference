/* Test for csycon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

#define SYCON_LABEL "csycon"
#define SYCON_COMPLEX_TYPE float _Complex
#define SYCON_REAL_TYPE float
#define SYCON_CALL csycon_
#define SYCON_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define SYCON_COMPLEX_TWO (2.0F + 0.0F * _Complex_I)
#define SYCON_REAL_ZERO 0.0F
#define SYCON_REAL_ONE 1.0F
#define SYCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "sycon_complex_test_template.h"

int main(void) {
    srand(42);
    SYCON_RUN_COMPLEX_TESTS();
    print_test_summary("csycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
