#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_sendrecv_is_a_single_rank_no_op(void) {
    TEST_SUITE("fb_nccl_sendrecv basic");
    TEST_CASE("fb_nccl_sendrecv leaves the receive buffer unchanged in the single-rank reference");

    const float sendbuf[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float recvbuf[4] = {9.0F, 8.0F, 7.0F, 6.0F};

    ASSERT_EQ_INT((int)fb_nccl_sendrecv(sendbuf, 4, 1, recvbuf, 4, 2),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_sendrecv status");
    ASSERT_EQ_FLT(recvbuf[0], 9.0F, 1e-6F, "fb_nccl_sendrecv recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 8.0F, 1e-6F, "fb_nccl_sendrecv recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 7.0F, 1e-6F, "fb_nccl_sendrecv recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 6.0F, 1e-6F, "fb_nccl_sendrecv recv[3]");
}

static void test_fb_nccl_sendrecv_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_sendrecv accepts in-place buffers");

    float buffer[3] = {5.0F, 6.0F, 7.0F};

    ASSERT_EQ_INT((int)fb_nccl_sendrecv(buffer, 3, 0, buffer, 3, 0),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_sendrecv in-place status");
    ASSERT_EQ_FLT(buffer[0], 5.0F, 1e-6F, "fb_nccl_sendrecv in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 6.0F, 1e-6F, "fb_nccl_sendrecv in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 7.0F, 1e-6F, "fb_nccl_sendrecv in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_sendrecv_is_a_single_rank_no_op();
    test_fb_nccl_sendrecv_accepts_in_place_buffers();
    print_test_summary("fb_nccl_sendrecv basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
