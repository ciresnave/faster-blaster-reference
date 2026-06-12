#include "../test_common.h"
#include <blas_reference.h>

#define TBCON_LABEL "dtbcon"
#define TBCON_SCALAR_TYPE double
#define TBCON_CALL dtbcon_
#define TBCON_ZERO 0.0
#define TBCON_ONE 1.0
#define TBCON_TWO 2.0
#define TBCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tbcon_real_test_template.h"

int main(void) {
    TBCON_RUN_REAL_TESTS();
    print_test_summary("dtbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
