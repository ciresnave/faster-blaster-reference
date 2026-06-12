#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_reduce_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_reduce basic");
    TEST_CASE("fb_nccl_reduce rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_reduce(NULL, recvbuf, 3, FB_NCCL_SUM, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reduce rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_reduce(sendbuf, NULL, 3, FB_NCCL_SUM, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reduce rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_reduce(sendbuf, recvbuf, 0, FB_NCCL_SUM, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reduce rejects nonpositive element count");
}

static void test_fb_nccl_reduce_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_reduce copies the payload for a single rank");

    const float sendbuf[4] = {-1.5F, 2.0F, 0.25F, 8.0F};
    float recvbuf[4] = {9.0F, 9.0F, 9.0F, 9.0F};

    ASSERT_EQ_INT((int)fb_nccl_reduce(sendbuf, recvbuf, 4, FB_NCCL_PROD, 7),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_reduce status");
    ASSERT_EQ_FLT(recvbuf[0], -1.5F, 1e-6F, "fb_nccl_reduce recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 2.0F, 1e-6F, "fb_nccl_reduce recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 0.25F, 1e-6F, "fb_nccl_reduce recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 8.0F, 1e-6F, "fb_nccl_reduce recv[3]");
}

static void test_fb_nccl_reduce_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_reduce accepts in-place buffers");

    float buffer[3] = {4.0F, 5.0F, 6.0F};

    ASSERT_EQ_INT((int)fb_nccl_reduce(buffer, buffer, 3, FB_NCCL_MIN, 1),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_reduce in-place status");
    ASSERT_EQ_FLT(buffer[0], 4.0F, 1e-6F, "fb_nccl_reduce in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 5.0F, 1e-6F, "fb_nccl_reduce in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 6.0F, 1e-6F, "fb_nccl_reduce in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_reduce_rejects_invalid_args();
    test_fb_nccl_reduce_copies_payload_for_single_rank();
    test_fb_nccl_reduce_accepts_in_place_buffers();
    print_test_summary("fb_nccl_reduce basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}