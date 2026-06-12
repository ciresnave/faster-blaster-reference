#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_is_gmp_mpfr_enabled_basic");

    TEST_CASE("fb_precision_is_gmp_mpfr_enabled compile flag");
    int enabled = fb_precision_is_gmp_mpfr_enabled();
    ASSERT_TRUE(enabled == 0 || enabled == 1, "gmp/mpfr availability is boolean");
    ASSERT_EQ_INT(enabled, FB_USE_GMP_MPFR, "availability matches compile-time flag");

    TEST_CASE("fb_precision_is_gmp_mpfr_enabled stable across init and cleanup");
    ASSERT_EQ_INT((int)fb_precision_init(), (int)FB_SUCCESS, "init before capability check");
    int enabled_after_init = fb_precision_is_gmp_mpfr_enabled();
    if (enabled_after_init != enabled) {
        fail_message("gmp/mpfr availability should not change after init");
    }
    ASSERT_EQ_INT(enabled_after_init, enabled, "availability unchanged after init");
    ASSERT_EQ_INT((int)fb_precision_cleanup(), (int)FB_SUCCESS, "cleanup after capability check");
    int enabled_after_cleanup = fb_precision_is_gmp_mpfr_enabled();
    ASSERT_EQ_INT(enabled_after_cleanup, enabled, "availability unchanged after cleanup");
    ASSERT_TRUE(enabled_after_cleanup == 0 || enabled_after_cleanup == 1, "availability stays boolean");

    print_test_summary("fb_precision_is_gmp_mpfr_enabled_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
