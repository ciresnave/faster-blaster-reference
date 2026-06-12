#include "../test_common.h"
#include <blas_reference.h>

#define UNG2L_LABEL "cung2l"
#define UNG2L_MATRIX_TYPE float _Complex
#define UNG2L_CALL cung2l_
#define UNG2L_ZERO (0.0F + (0.0F * _Complex_I))
#define UNG2L_ONE (1.0F + (0.0F * _Complex_I))
#define UNG2L_I (0.0F + (1.0F * _Complex_I))
#define UNG2L_NEG_I (0.0F - (1.0F * _Complex_I))
#define UNG2L_SENTINEL (99.0F + (0.0F * _Complex_I))
#define UNG2L_ASSERT_EQ(actual, expected, label)                                                                       \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "ung2l_complex_test_template.h"

int main(void) {
    UNG2L_RUN_COMPLEX_TESTS();
    print_test_summary("cung2l_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
