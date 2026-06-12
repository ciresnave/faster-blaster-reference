#include "../test_common.h"
#include <blas_reference.h>

#define TBCON_LABEL "stbcon"
#define TBCON_SCALAR_TYPE float
#define TBCON_CALL stbcon_
#define TBCON_ZERO 0.0F
#define TBCON_ONE 1.0F
#define TBCON_TWO 2.0F
#define TBCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tbcon_real_test_template.h"

int main(void) {
    TBCON_RUN_REAL_TESTS();
    print_test_summary("stbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
