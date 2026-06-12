#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_allreduce_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_allreduce basic");
    TEST_CASE("fb_nccl_allreduce rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_allreduce(NULL, recvbuf, 3, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_allreduce rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_allreduce(sendbuf, NULL, 3, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_allreduce rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_allreduce(sendbuf, recvbuf, 0, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_allreduce rejects nonpositive element count");
}

static void test_fb_nccl_allreduce_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_allreduce copies the payload for a single rank");

    const float sendbuf[4] = {1.5F, -2.0F, 3.25F, 4.5F};
    float recvbuf[4] = {-1.0F, -1.0F, -1.0F, -1.0F};

    ASSERT_EQ_INT((int)fb_nccl_allreduce(sendbuf, recvbuf, 4, FB_NCCL_MAX),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_allreduce status");
    ASSERT_EQ_FLT(recvbuf[0], 1.5F, 1e-6F, "fb_nccl_allreduce recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], -2.0F, 1e-6F, "fb_nccl_allreduce recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 3.25F, 1e-6F, "fb_nccl_allreduce recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 4.5F, 1e-6F, "fb_nccl_allreduce recv[3]");
}

static void test_fb_nccl_allreduce_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_allreduce accepts in-place buffers");

    float buffer[3] = {7.0F, 8.0F, 9.0F};

    ASSERT_EQ_INT((int)fb_nccl_allreduce(buffer, buffer, 3, FB_NCCL_AVG),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_allreduce in-place status");
    ASSERT_EQ_FLT(buffer[0], 7.0F, 1e-6F, "fb_nccl_allreduce in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 8.0F, 1e-6F, "fb_nccl_allreduce in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 9.0F, 1e-6F, "fb_nccl_allreduce in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_allreduce_rejects_invalid_args();
    test_fb_nccl_allreduce_copies_payload_for_single_rank();
    test_fb_nccl_allreduce_accepts_in_place_buffers();
    print_test_summary("fb_nccl_allreduce basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}