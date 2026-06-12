#include "../test_common.h"
#include <blas_reference.h>

#define TRCON_LABEL "ctrcon"
#define TRCON_MATRIX_TYPE float _Complex
#define TRCON_REAL_TYPE float
#define TRCON_CALL ctrcon_
#define TRCON_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define TRCON_COMPLEX_TWO (2.0F + 0.0F * _Complex_I)
#define TRCON_REAL_ZERO 0.0F
#define TRCON_REAL_ONE 1.0F
#define TRCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "trcon_complex_test_template.h"

int main(void) {
    TRCON_RUN_COMPLEX_TESTS();
    print_test_summary("ctrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
