#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_recv_is_a_single_rank_no_op(void) {
    TEST_SUITE("fb_nccl_recv basic");
    TEST_CASE("fb_nccl_recv succeeds for the single-rank reference");

    float buffer[4] = {9.0F, 8.0F, 7.0F, 6.0F};

    ASSERT_EQ_INT((int)fb_nccl_recv(buffer, 4, 2),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_recv status");
    ASSERT_EQ_FLT(buffer[0], 9.0F, 1e-6F, "fb_nccl_recv buf[0]");
    ASSERT_EQ_FLT(buffer[1], 8.0F, 1e-6F, "fb_nccl_recv buf[1]");
    ASSERT_EQ_FLT(buffer[2], 7.0F, 1e-6F, "fb_nccl_recv buf[2]");
    ASSERT_EQ_FLT(buffer[3], 6.0F, 1e-6F, "fb_nccl_recv buf[3]");
}

static void test_fb_nccl_recv_accepts_null_zero_count(void) {
    TEST_CASE("fb_nccl_recv accepts null buffers for a zero-count single-rank no-op");

    ASSERT_EQ_INT((int)fb_nccl_recv(NULL, 0, 0),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_recv null zero-count status");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_recv_is_a_single_rank_no_op();
    test_fb_nccl_recv_accepts_null_zero_count();
    print_test_summary("fb_nccl_recv basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}