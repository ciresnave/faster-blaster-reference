#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_cleanup_basic");

    TEST_CASE("fb_precision_cleanup from uninitialized state");
    ASSERT_EQ_INT((int)fb_precision_cleanup(), (int)FB_SUCCESS, "pre-cleanup succeeds");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 0, "dispatcher starts uninitialized");
    fb_blas_status_t status = fb_precision_cleanup();
    if (status != FB_SUCCESS) {
        fail_message("cleanup should return success even when not initialized");
    }
    ASSERT_EQ_INT((int)status, (int)FB_SUCCESS, "cleanup status when already clean");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 0, "dispatcher remains uninitialized");

    TEST_CASE("fb_precision_cleanup after init");
    ASSERT_EQ_INT((int)fb_precision_init(), (int)FB_SUCCESS, "init for cleanup test");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 1, "dispatcher initialized before cleanup");
    status = fb_precision_cleanup();
    if (status != FB_SUCCESS) {
        fail_message("cleanup after init should return success");
    }
    ASSERT_EQ_INT((int)status, (int)FB_SUCCESS, "cleanup status after init");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 0, "dispatcher resets to uninitialized");

    print_test_summary("fb_precision_cleanup_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
