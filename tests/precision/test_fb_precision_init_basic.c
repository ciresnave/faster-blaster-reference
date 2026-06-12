#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_init_basic");

    TEST_CASE("fb_precision_init from clean state");
    ASSERT_EQ_INT((int)fb_precision_cleanup(), (int)FB_SUCCESS, "cleanup establishes clean state");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 0, "dispatcher starts uninitialized");
    fb_blas_status_t status = fb_precision_init();
    if (status != FB_SUCCESS) {
        fail_message("fb_precision_init should return success from a clean state");
    }
    ASSERT_EQ_INT((int)status, (int)FB_SUCCESS, "init status");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 1, "dispatcher becomes initialized");

    TEST_CASE("fb_precision_init repeated calls");
    status = fb_precision_init();
    if (status != FB_SUCCESS) {
        fail_message("repeated fb_precision_init should remain successful");
    }
    ASSERT_EQ_INT((int)status, (int)FB_SUCCESS, "second init status");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 1, "dispatcher stays initialized after second init");

    ASSERT_EQ_INT((int)fb_precision_cleanup(), (int)FB_SUCCESS, "cleanup leaves shared state clean");

    print_test_summary("fb_precision_init_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
