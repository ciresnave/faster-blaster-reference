#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_mpfr_config_validate_accepts_defaults_and_rejects_invalid_input(void) {
    TEST_SUITE("fb_mpfr_config_validate basic");
    TEST_CASE("fb_mpfr_config_validate accepts defaults and rejects invalid input");

    {
        fb_mpfr_config_t valid = fb_mpfr_config_default();
        fb_mpfr_config_t invalid = fb_mpfr_config_custom(64, 0);

        invalid.precision = 0;

        ASSERT_EQ_INT(fb_mpfr_config_validate(&valid), 1, "default config is valid");
        ASSERT_EQ_INT(fb_mpfr_config_validate(NULL), 0, "null config is invalid");
        ASSERT_EQ_INT(fb_mpfr_config_validate(&invalid), 0, "zero precision is invalid");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_mpfr_config_validate_accepts_defaults_and_rejects_invalid_input();
    print_test_summary("fb_mpfr_config_validate");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}