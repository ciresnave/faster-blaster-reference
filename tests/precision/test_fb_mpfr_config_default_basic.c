#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_mpfr_config_default_returns_reasonable_defaults(void) {
    TEST_SUITE("fb_mpfr_config_default basic");
    TEST_CASE("fb_mpfr_config_default returns a usable default config");

    {
        fb_mpfr_config_t config = fb_mpfr_config_default();

        ASSERT_TRUE(config.precision >= 53, "default precision should be at least double precision");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_mpfr_config_default_returns_reasonable_defaults();
    print_test_summary("fb_mpfr_config_default");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}