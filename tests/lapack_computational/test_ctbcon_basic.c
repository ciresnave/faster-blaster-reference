#include "../test_common.h"
#include <blas_reference.h>

#define TBCON_LABEL "ctbcon"
#define TBCON_COMPLEX_TYPE float _Complex
#define TBCON_REAL_TYPE float
#define TBCON_CALL ctbcon_
#define TBCON_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define TBCON_COMPLEX_TWO (2.0F + 0.0F * _Complex_I)
#define TBCON_REAL_ZERO 0.0F
#define TBCON_REAL_ONE 1.0F
#define TBCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tbcon_complex_test_template.h"

int main(void) {
    TBCON_RUN_COMPLEX_TESTS();
    print_test_summary("ctbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
