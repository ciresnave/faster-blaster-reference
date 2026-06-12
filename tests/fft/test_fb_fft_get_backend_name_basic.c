#include "fb_fft.h"
#include "test_common.h"

#include <string.h>

static void test_fb_fft_get_backend_name_returns_reference_backend(void) {
    TEST_CASE("fb_fft_get_backend_name returns a non-empty reference backend name");

    const char *name = fb_fft_get_backend_name();

    ASSERT_TRUE(name != NULL, "backend name non-NULL");
    ASSERT_TRUE(name != NULL && strlen(name) > 0, "backend name non-empty");
    ASSERT_TRUE(name != NULL && strstr(name, "reference") != NULL,
                "backend name mentions reference");
}

int main(void) {
    TEST_SUITE("fb_fft_get_backend_name_basic");
    test_fb_fft_get_backend_name_returns_reference_backend();
    print_test_summary("fb_fft_get_backend_name_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}