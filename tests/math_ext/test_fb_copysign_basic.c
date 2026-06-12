#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_copysign_applies_the_sign_of_the_second_operand(void) {
    TEST_SUITE("fb_copysign basic");
    TEST_CASE("fb_copysign applies the sign of the second operand");

    ASSERT_TRUE(fb_copysign(3.5, -1.0) == -3.5, "fb_copysign(3.5,-1.0) == -3.5");
    ASSERT_TRUE(fb_copysign(-7.0, 2.0) == 7.0, "fb_copysign(-7.0,2.0) == 7.0");
}

int main(void) {
    reset_test_stats();
    test_fb_copysign_applies_the_sign_of_the_second_operand();
    print_test_summary("fb_copysign basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}