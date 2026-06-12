#include "../test_common.h"
#include <blas_reference.h>

#define SPCON_LABEL "sspcon"
#define SPCON_SCALAR_TYPE float
#define SPCON_CALL sspcon_
#define SPCON_ZERO 0.0F
#define SPCON_ONE 1.0F
#define SPCON_TWO 2.0F
#define SPCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "spcon_real_test_template.h"

int main(void) {
    SPCON_RUN_REAL_TESTS();
    print_test_summary("sspcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
