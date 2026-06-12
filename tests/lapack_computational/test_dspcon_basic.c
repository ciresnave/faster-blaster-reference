#include "../test_common.h"
#include <blas_reference.h>

#define SPCON_LABEL "dspcon"
#define SPCON_SCALAR_TYPE double
#define SPCON_CALL dspcon_
#define SPCON_ZERO 0.0
#define SPCON_ONE 1.0
#define SPCON_TWO 2.0
#define SPCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "spcon_real_test_template.h"

int main(void) {
    SPCON_RUN_REAL_TESTS();
    print_test_summary("dspcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
