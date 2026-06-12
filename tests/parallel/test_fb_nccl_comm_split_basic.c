#include "fb_nccl.h"
#include "test_common.h"
#include <stdint.h>

static void test_fb_nccl_comm_split_accepts_null_output(void) {
    TEST_SUITE("fb_nccl_comm_split basic");
    TEST_CASE("fb_nccl_comm_split accepts a null communicator output");

    ASSERT_EQ_INT((int)fb_nccl_comm_split(1, 2, NULL),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_comm_split null output status");
}

static void test_fb_nccl_comm_split_clears_the_output_pointer(void) {
    TEST_CASE("fb_nccl_comm_split clears the output communicator pointer");

    void *new_comm = (void *)(uintptr_t)0x1;

    ASSERT_EQ_INT((int)fb_nccl_comm_split(5, 9, &new_comm),
                  (int)FB_STATUS_SUCCESS,
                  "fb_nccl_comm_split status");
    ASSERT_TRUE(new_comm == NULL,
                "fb_nccl_comm_split clears the communicator output");
}

int main(void) {
    reset_test_stats();
    test_fb_nccl_comm_split_accepts_null_output();
    test_fb_nccl_comm_split_clears_the_output_pointer();
    print_test_summary("fb_nccl_comm_split basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}