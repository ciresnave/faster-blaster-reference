#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_send_is_a_single_rank_no_op(void) {
    TEST_SUITE("fb_nccl_send basic");
    TEST_CASE("fb_nccl_send succeeds for the single-rank reference");

    const float buffer[4] = {1.0F, 2.0F, 3.0F, 4.0F};

    ASSERT_EQ_INT((int)fb_nccl_send(buffer, 4, 3),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_send status");
    ASSERT_EQ_FLT(buffer[0], 1.0F, 1e-6F, "fb_nccl_send buf[0]");
    ASSERT_EQ_FLT(buffer[1], 2.0F, 1e-6F, "fb_nccl_send buf[1]");
    ASSERT_EQ_FLT(buffer[2], 3.0F, 1e-6F, "fb_nccl_send buf[2]");
    ASSERT_EQ_FLT(buffer[3], 4.0F, 1e-6F, "fb_nccl_send buf[3]");
}

static void test_fb_nccl_send_accepts_null_zero_count(void) {
    TEST_CASE("fb_nccl_send accepts null buffers for a zero-count single-rank no-op");

    ASSERT_EQ_INT((int)fb_nccl_send(NULL, 0, 0),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_send null zero-count status");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_send_is_a_single_rank_no_op();
    test_fb_nccl_send_accepts_null_zero_count();
    print_test_summary("fb_nccl_send basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}