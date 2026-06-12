#include "../test_common.h"
#include <blas_reference.h>

#define TRCON_LABEL "dtrcon"
#define TRCON_SCALAR_TYPE double
#define TRCON_CALL dtrcon_
#define TRCON_ZERO 0.0
#define TRCON_ONE 1.0
#define TRCON_TWO 2.0
#define TRCON_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trcon_real_test_template.h"

int main(void) {
    TRCON_RUN_REAL_TESTS();
    print_test_summary("dtrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
