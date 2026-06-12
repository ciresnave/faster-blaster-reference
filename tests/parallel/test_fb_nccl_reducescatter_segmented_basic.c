#include "fb_nccl.h"
#include "test_common.h"

static void test_fb_nccl_reducescatter_segmented_rejects_invalid_args(void) {
    TEST_SUITE("fb_nccl_reducescatter_segmented basic");
    TEST_CASE("fb_nccl_reducescatter_segmented rejects invalid arguments");

    const float sendbuf[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float recvbuf[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    const int recvcounts[2] = {2, 3};
    const int bad_recvcounts[2] = {2, -1};

    ASSERT_EQ_INT((int)fb_nccl_reducescatter_segmented(NULL, recvbuf, recvcounts, 2, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter_segmented rejects null send buffer");
    ASSERT_EQ_INT((int)fb_nccl_reducescatter_segmented(sendbuf, NULL, recvcounts, 2, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter_segmented rejects null receive buffer");
    ASSERT_EQ_INT((int)fb_nccl_reducescatter_segmented(sendbuf, recvbuf, NULL, 2, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter_segmented rejects null recvcounts");
    ASSERT_EQ_INT((int)fb_nccl_reducescatter_segmented(sendbuf, recvbuf, recvcounts, 0, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter_segmented rejects nonpositive segment count");
    ASSERT_EQ_INT((int)fb_nccl_reducescatter_segmented(sendbuf, recvbuf, bad_recvcounts, 2, FB_NCCL_SUM),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_nccl_reducescatter_segmented rejects negative segment sizes");
}

static void test_fb_nccl_reducescatter_segmented_copies_all_segments_for_single_rank(void) {
    TEST_CASE("fb_nccl_reducescatter_segmented copies the full segmented payload for a single rank");

    const float sendbuf[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float recvbuf[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    const int recvcounts[2] = {2, 3};

    ASSERT_EQ_INT((int)fb_nccl_reducescatter_segmented(sendbuf, recvbuf, recvcounts, 2, FB_NCCL_MAX),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_reducescatter_segmented status");
    ASSERT_EQ_FLT(recvbuf[0], 1.0F, 1e-6F, "fb_nccl_reducescatter_segmented recv[0]");
    ASSERT_EQ_FLT(recvbuf[1], 2.0F, 1e-6F, "fb_nccl_reducescatter_segmented recv[1]");
    ASSERT_EQ_FLT(recvbuf[2], 3.0F, 1e-6F, "fb_nccl_reducescatter_segmented recv[2]");
    ASSERT_EQ_FLT(recvbuf[3], 4.0F, 1e-6F, "fb_nccl_reducescatter_segmented recv[3]");
    ASSERT_EQ_FLT(recvbuf[4], 5.0F, 1e-6F, "fb_nccl_reducescatter_segmented recv[4]");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_reducescatter_segmented_rejects_invalid_args();
    test_fb_nccl_reducescatter_segmented_copies_all_segments_for_single_rank();
    print_test_summary("fb_nccl_reducescatter_segmented basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
