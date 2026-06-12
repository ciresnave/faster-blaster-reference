#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_alltoall_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_alltoall basic");
    TEST_CASE("fb_nccl_alltoall rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_alltoall(NULL, recvbuf, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_alltoall rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_alltoall(sendbuf, NULL, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_alltoall rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_alltoall(sendbuf, recvbuf, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_alltoall rejects nonpositive element count");
}

static void test_fb_nccl_alltoall_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_alltoall copies the payload for a single rank");

    const float sendbuf[4] = {9.0F, 7.0F, 5.0F, 3.0F};
    float recvbuf[4] = {-2.0F, -2.0F, -2.0F, -2.0F};

    ASSERT_EQ_INT((int)fb_nccl_alltoall(sendbuf, recvbuf, 4),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_alltoall status");
    ASSERT_EQ_FLT(recvbuf[0], 9.0F, 1e-6F, "fb_nccl_alltoall recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 7.0F, 1e-6F, "fb_nccl_alltoall recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 5.0F, 1e-6F, "fb_nccl_alltoall recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 3.0F, 1e-6F, "fb_nccl_alltoall recv[3]");
}

static void test_fb_nccl_alltoall_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_alltoall accepts in-place buffers");

    float buffer[3] = {10.0F, 20.0F, 30.0F};

    ASSERT_EQ_INT((int)fb_nccl_alltoall(buffer, buffer, 3),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_alltoall in-place status");
    ASSERT_EQ_FLT(buffer[0], 10.0F, 1e-6F, "fb_nccl_alltoall in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 20.0F, 1e-6F, "fb_nccl_alltoall in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 30.0F, 1e-6F, "fb_nccl_alltoall in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_alltoall_rejects_invalid_args();
    test_fb_nccl_alltoall_copies_payload_for_single_rank();
    test_fb_nccl_alltoall_accepts_in_place_buffers();
    print_test_summary("fb_nccl_alltoall basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}