#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_group_start_succeeds(void) {
    TEST_SUITE("fb_nccl_group_start basic");
    TEST_CASE("fb_nccl_group_start succeeds for the single-rank reference");

    ASSERT_EQ_INT((int)fb_nccl_group_start(),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_group_start status");
}

static void test_fb_nccl_group_start_can_be_called_repeatedly(void) {
    TEST_CASE("fb_nccl_group_start can be called repeatedly");

    ASSERT_EQ_INT((int)fb_nccl_group_start(),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_group_start repeated status 1");
    ASSERT_EQ_INT((int)fb_nccl_group_start(),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_group_start repeated status 2");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_group_start_succeeds();
    test_fb_nccl_group_start_can_be_called_repeatedly();
    print_test_summary("fb_nccl_group_start basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}