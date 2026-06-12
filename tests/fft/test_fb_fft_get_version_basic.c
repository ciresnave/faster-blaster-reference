#include "fb_fft.h"
#include "test_common.h"

#include <string.h>

static void test_fb_fft_get_version_returns_expected_string(void) {
    TEST_CASE("fb_fft_get_version returns a stable non-empty version string");

    const char *version = fb_fft_get_version();

    ASSERT_TRUE(version != NULL, "version non-NULL");
    ASSERT_TRUE(version != NULL && strlen(version) > 0, "version non-empty");
    ASSERT_TRUE(version != NULL && strcmp(version, "1.0") == 0, "version string matches reference impl");
}

int main(void) {
    TEST_SUITE("fb_fft_get_version_basic");
    test_fb_fft_get_version_returns_expected_string();
    print_test_summary("fb_fft_get_version_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}