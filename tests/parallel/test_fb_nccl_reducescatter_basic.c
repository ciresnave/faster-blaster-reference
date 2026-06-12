#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_reducescatter_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_reducescatter basic");
    TEST_CASE("fb_nccl_reducescatter rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_reducescatter(NULL, recvbuf, 3, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_reducescatter(sendbuf, NULL, 3, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_reducescatter(sendbuf, recvbuf, 0, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter rejects nonpositive receive count");
}

static void test_fb_nccl_reducescatter_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_reducescatter copies the receive chunk for a single rank");

    const float sendbuf[4] = {2.0F, 4.0F, 6.0F, 8.0F};
    float recvbuf[4] = {-1.0F, -1.0F, -1.0F, -1.0F};

    ASSERT_EQ_INT((int)fb_nccl_reducescatter(sendbuf, recvbuf, 4, FB_NCCL_MAX),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_reducescatter status");
    ASSERT_EQ_FLT(recvbuf[0], 2.0F, 1e-6F, "fb_nccl_reducescatter recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 4.0F, 1e-6F, "fb_nccl_reducescatter recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 6.0F, 1e-6F, "fb_nccl_reducescatter recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 8.0F, 1e-6F, "fb_nccl_reducescatter recv[3]");
}

static void test_fb_nccl_reducescatter_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_reducescatter accepts in-place buffers");

    float buffer[3] = {3.0F, 6.0F, 9.0F};

    ASSERT_EQ_INT((int)fb_nccl_reducescatter(buffer, buffer, 3, FB_NCCL_AVG),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_reducescatter in-place status");
    ASSERT_EQ_FLT(buffer[0], 3.0F, 1e-6F, "fb_nccl_reducescatter in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 6.0F, 1e-6F, "fb_nccl_reducescatter in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 9.0F, 1e-6F, "fb_nccl_reducescatter in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_reducescatter_rejects_invalid_args();
    test_fb_nccl_reducescatter_copies_payload_for_single_rank();
    test_fb_nccl_reducescatter_accepts_in_place_buffers();
    print_test_summary("fb_nccl_reducescatter basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}