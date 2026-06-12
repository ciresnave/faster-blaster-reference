#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_group_end_succeeds(void) {
    TEST_SUITE("fb_nccl_group_end basic");
    TEST_CASE("fb_nccl_group_end succeeds for the single-rank reference");

    ASSERT_EQ_INT((int)fb_nccl_group_end(),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_group_end status");
}

static void test_fb_nccl_group_end_can_be_called_repeatedly(void) {
    TEST_CASE("fb_nccl_group_end can be called repeatedly");

    ASSERT_EQ_INT((int)fb_nccl_group_end(),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_group_end repeated status 1");
    ASSERT_EQ_INT((int)fb_nccl_group_end(),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_group_end repeated status 2");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_group_end_succeeds();
    test_fb_nccl_group_end_can_be_called_repeatedly();
    print_test_summary("fb_nccl_group_end basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}