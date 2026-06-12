#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_gather_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_gather basic");
    TEST_CASE("fb_nccl_gather rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_gather(NULL, recvbuf, 3, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_gather rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_gather(sendbuf, NULL, 3, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_gather rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_gather(sendbuf, recvbuf, 0, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_gather rejects nonpositive send count");
}

static void test_fb_nccl_gather_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_gather copies the payload for a single rank");

    const float sendbuf[4] = {-3.0F, -1.0F, 1.0F, 3.0F};
    float recvbuf[4] = {6.0F, 6.0F, 6.0F, 6.0F};

    ASSERT_EQ_INT((int)fb_nccl_gather(sendbuf, recvbuf, 4, 2),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_gather status");
    ASSERT_EQ_FLT(recvbuf[0], -3.0F, 1e-6F, "fb_nccl_gather recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], -1.0F, 1e-6F, "fb_nccl_gather recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 1.0F, 1e-6F, "fb_nccl_gather recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 3.0F, 1e-6F, "fb_nccl_gather recv[3]");
}

static void test_fb_nccl_gather_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_gather accepts in-place buffers");

    float buffer[3] = {2.0F, 5.0F, 8.0F};

    ASSERT_EQ_INT((int)fb_nccl_gather(buffer, buffer, 3, 1),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_gather in-place status");
    ASSERT_EQ_FLT(buffer[0], 2.0F, 1e-6F, "fb_nccl_gather in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 5.0F, 1e-6F, "fb_nccl_gather in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 8.0F, 1e-6F, "fb_nccl_gather in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_gather_rejects_invalid_args();
    test_fb_nccl_gather_copies_payload_for_single_rank();
    test_fb_nccl_gather_accepts_in_place_buffers();
    print_test_summary("fb_nccl_gather basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}