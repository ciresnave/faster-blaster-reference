#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_broadcast_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_broadcast basic");
    TEST_CASE("fb_nccl_broadcast rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_broadcast(NULL, recvbuf, 3, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_broadcast rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_broadcast(sendbuf, NULL, 3, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_broadcast rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_broadcast(sendbuf, recvbuf, 0, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_broadcast rejects nonpositive element count");
}

static void test_fb_nccl_broadcast_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_broadcast copies the root payload for a single rank");

    const float sendbuf[4] = {-4.0F, -2.0F, 2.0F, 4.0F};
    float recvbuf[4] = {5.0F, 5.0F, 5.0F, 5.0F};

    ASSERT_EQ_INT((int)fb_nccl_broadcast(sendbuf, recvbuf, 4, 3),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_broadcast status");
    ASSERT_EQ_FLT(recvbuf[0], -4.0F, 1e-6F, "fb_nccl_broadcast recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], -2.0F, 1e-6F, "fb_nccl_broadcast recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 2.0F, 1e-6F, "fb_nccl_broadcast recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 4.0F, 1e-6F, "fb_nccl_broadcast recv[3]");
}

static void test_fb_nccl_broadcast_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_broadcast accepts in-place buffers");

    float buffer[3] = {7.0F, 3.0F, 1.0F};

    ASSERT_EQ_INT((int)fb_nccl_broadcast(buffer, buffer, 3, 1),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_broadcast in-place status");
    ASSERT_EQ_FLT(buffer[0], 7.0F, 1e-6F, "fb_nccl_broadcast in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 3.0F, 1e-6F, "fb_nccl_broadcast in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 1.0F, 1e-6F, "fb_nccl_broadcast in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_broadcast_rejects_invalid_args();
    test_fb_nccl_broadcast_copies_payload_for_single_rank();
    test_fb_nccl_broadcast_accepts_in_place_buffers();
    print_test_summary("fb_nccl_broadcast basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}