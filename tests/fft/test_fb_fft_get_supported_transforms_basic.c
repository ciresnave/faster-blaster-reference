#include "fb_fft.h"
#include "test_common.h"

#include <string.h>

static void test_fb_fft_get_supported_transforms_reports_expected_aliases(void) {
    TEST_CASE("fb_fft_get_supported_transforms returns the advertised transform list");

    const char *text = fb_fft_get_supported_transforms();

    ASSERT_TRUE(text != NULL, "supported transforms non-NULL");
    ASSERT_TRUE(text != NULL && strstr(text, "c2c") != NULL, "supported transforms contains c2c");
    ASSERT_TRUE(text != NULL && strstr(text, "r2c") != NULL, "supported transforms contains r2c");
    ASSERT_TRUE(text != NULL && strstr(text, "c2r") != NULL, "supported transforms contains c2r");
    ASSERT_TRUE(text != NULL && strstr(text, "z2z") != NULL, "supported transforms contains z2z");
}

int main(void) {
    TEST_SUITE("fb_fft_get_supported_transforms_basic");
    test_fb_fft_get_supported_transforms_reports_expected_aliases();
    print_test_summary("fb_fft_get_supported_transforms_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}