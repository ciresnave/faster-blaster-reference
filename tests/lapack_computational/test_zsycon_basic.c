/* Test for zsycon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

#define SYCON_LABEL "zsycon"
#define SYCON_COMPLEX_TYPE double _Complex
#define SYCON_REAL_TYPE double
#define SYCON_CALL zsycon_
#define SYCON_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define SYCON_COMPLEX_TWO (2.0 + 0.0 * _Complex_I)
#define SYCON_REAL_ZERO 0.0
#define SYCON_REAL_ONE 1.0
#define SYCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "sycon_complex_test_template.h"

int main(void) {
    srand(42);
    SYCON_RUN_COMPLEX_TESTS();
    print_test_summary("zsycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
