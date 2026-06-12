#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_allgather_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_allgather basic");
    TEST_CASE("fb_nccl_allgather rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_allgather(NULL, recvbuf, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_allgather rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_allgather(sendbuf, NULL, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_allgather rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_allgather(sendbuf, recvbuf, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_allgather rejects nonpositive send count");
}

static void test_fb_nccl_allgather_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_allgather copies the payload for a single rank");

    const float sendbuf[4] = {0.5F, 1.5F, 2.5F, 3.5F};
    float recvbuf[4] = {-1.0F, -1.0F, -1.0F, -1.0F};

    ASSERT_EQ_INT((int)fb_nccl_allgather(sendbuf, recvbuf, 4),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_allgather status");
    ASSERT_EQ_FLT(recvbuf[0], 0.5F, 1e-6F, "fb_nccl_allgather recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 1.5F, 1e-6F, "fb_nccl_allgather recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 2.5F, 1e-6F, "fb_nccl_allgather recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 3.5F, 1e-6F, "fb_nccl_allgather recv[3]");
}

static void test_fb_nccl_allgather_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_allgather accepts in-place buffers");

    float buffer[3] = {11.0F, 12.0F, 13.0F};

    ASSERT_EQ_INT((int)fb_nccl_allgather(buffer, buffer, 3),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_allgather in-place status");
    ASSERT_EQ_FLT(buffer[0], 11.0F, 1e-6F, "fb_nccl_allgather in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 12.0F, 1e-6F, "fb_nccl_allgather in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 13.0F, 1e-6F, "fb_nccl_allgather in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_allgather_rejects_invalid_args();
    test_fb_nccl_allgather_copies_payload_for_single_rank();
    test_fb_nccl_allgather_accepts_in_place_buffers();
    print_test_summary("fb_nccl_allgather basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}