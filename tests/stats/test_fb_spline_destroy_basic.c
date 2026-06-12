#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_destroy_releases_valid_handle(void) {
    TEST_CASE("fb_spline_destroy releases a valid spline handle");

    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "fb_spline_destroy status");
}

static void test_fb_spline_destroy_invalid_args(void) {
    TEST_CASE("fb_spline_destroy rejects invalid arguments");

    ASSERT_EQ_INT((int)fb_spline_destroy(NULL), (int)FB_STATUS_INVALID_ARG, "fb_spline_destroy rejects null handle");
}

int main(void) {
    TEST_SUITE("fb_spline_destroy basic");
    reset_test_stats();

    test_fb_spline_destroy_releases_valid_handle();
    test_fb_spline_destroy_invalid_args();

    print_test_summary("fb_spline_destroy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}