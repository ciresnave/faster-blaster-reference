#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_is_initialized_basic");

    TEST_CASE("fb_precision_is_initialized before init");
    ASSERT_EQ_INT((int)fb_precision_cleanup(), (int)FB_SUCCESS, "cleanup establishes baseline state");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 0, "dispatcher is initially uninitialized");

    TEST_CASE("fb_precision_is_initialized tracks state transitions");
    fb_blas_status_t status = fb_precision_init();
    if (status != FB_SUCCESS) {
        fail_message("init should succeed before checking initialized state");
    }
    ASSERT_EQ_INT((int)status, (int)FB_SUCCESS, "init status");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 1, "dispatcher reports initialized after init");
    status = fb_precision_cleanup();
    if (status != FB_SUCCESS) {
        fail_message("cleanup should succeed before final initialized check");
    }
    ASSERT_EQ_INT((int)status, (int)FB_SUCCESS, "cleanup status");
    ASSERT_EQ_INT(fb_precision_is_initialized(), 0, "dispatcher reports uninitialized after cleanup");

    print_test_summary("fb_precision_is_initialized_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
