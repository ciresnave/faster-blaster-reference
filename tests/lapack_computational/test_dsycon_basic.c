/* Test for dsycon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

#define SYCON_LABEL "dsycon"
#define SYCON_SCALAR_TYPE double
#define SYCON_CALL dsycon_
#define SYCON_ZERO 0.0
#define SYCON_ONE 1.0
#define SYCON_TWO 2.0
#define SYCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "sycon_real_test_template.h"

int main(void) {
    srand(42);
    SYCON_RUN_REAL_TESTS();
    print_test_summary("dsycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
