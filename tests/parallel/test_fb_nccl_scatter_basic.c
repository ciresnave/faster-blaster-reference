#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_scatter_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_scatter basic");
    TEST_CASE("fb_nccl_scatter rejects invalid arguments");

    const float sendbuf[3] = {1.0F, 2.0F, 3.0F};
    float recvbuf[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_nccl_scatter(NULL, recvbuf, 3, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_scatter rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_scatter(sendbuf, NULL, 3, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_scatter rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_scatter(sendbuf, recvbuf, 0, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_scatter rejects nonpositive receive count");
}

static void test_fb_nccl_scatter_copies_payload_for_single_rank(void) {
    TEST_CASE("fb_nccl_scatter copies the root chunk for a single rank");

    const float sendbuf[4] = {4.0F, 3.0F, 2.0F, 1.0F};
    float recvbuf[4] = {-5.0F, -5.0F, -5.0F, -5.0F};

    ASSERT_EQ_INT((int)fb_nccl_scatter(sendbuf, recvbuf, 4, 4),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_scatter status");
    ASSERT_EQ_FLT(recvbuf[0], 4.0F, 1e-6F, "fb_nccl_scatter recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 3.0F, 1e-6F, "fb_nccl_scatter recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 2.0F, 1e-6F, "fb_nccl_scatter recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 1.0F, 1e-6F, "fb_nccl_scatter recv[3]");
}

static void test_fb_nccl_scatter_accepts_in_place_buffers(void) {
    TEST_CASE("fb_nccl_scatter accepts in-place buffers");

    float buffer[3] = {8.0F, 6.0F, 4.0F};

    ASSERT_EQ_INT((int)fb_nccl_scatter(buffer, buffer, 3, 2),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_scatter in-place status");
    ASSERT_EQ_FLT(buffer[0], 8.0F, 1e-6F, "fb_nccl_scatter in-place recv[0]");
    ASSERT_EQ_FLT(buffer[1], 6.0F, 1e-6F, "fb_nccl_scatter in-place recv[1]");
    ASSERT_EQ_FLT(buffer[2], 4.0F, 1e-6F, "fb_nccl_scatter in-place recv[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_scatter_rejects_invalid_args();
    test_fb_nccl_scatter_copies_payload_for_single_rank();
    test_fb_nccl_scatter_accepts_in_place_buffers();
    print_test_summary("fb_nccl_scatter basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}