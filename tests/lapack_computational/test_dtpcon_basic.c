#include "../test_common.h"
#include <blas_reference.h>

#define TPCON_LABEL "dtpcon"
#define TPCON_SCALAR_TYPE double
#define TPCON_CALL dtpcon_
#define TPCON_ZERO 0.0
#define TPCON_ONE 1.0
#define TPCON_FOUR 4.0
#define TPCON_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tpcon_real_test_template.h"

int main(void) {
    TPCON_RUN_REAL_TESTS();
    print_test_summary("dtpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
