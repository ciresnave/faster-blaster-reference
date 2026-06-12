#include "../test_common.h"
#include <blas_reference.h>

#define TRCON_LABEL "strcon"
#define TRCON_SCALAR_TYPE float
#define TRCON_CALL strcon_
#define TRCON_ZERO 0.0F
#define TRCON_ONE 1.0F
#define TRCON_TWO 2.0F
#define TRCON_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "trcon_real_test_template.h"

int main(void) {
    TRCON_RUN_REAL_TESTS();
    print_test_summary("strcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
