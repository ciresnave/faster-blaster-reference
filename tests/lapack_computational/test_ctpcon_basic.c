#include "../test_common.h"
#include <blas_reference.h>

#define TPCON_LABEL "ctpcon"
#define TPCON_MATRIX_TYPE float _Complex
#define TPCON_REAL_TYPE float
#define TPCON_CALL ctpcon_
#define TPCON_COMPLEX_ZERO 0.0F
#define TPCON_COMPLEX_FOUR 4.0F
#define TPCON_REAL_ZERO 0.0F
#define TPCON_REAL_ONE 1.0F
#define TPCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tpcon_complex_test_template.h"

int main(void) {
    TPCON_RUN_COMPLEX_TESTS();
    print_test_summary("ctpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
