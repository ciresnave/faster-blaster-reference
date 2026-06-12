#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_adaptivepool_basic(void) {
    TEST_CASE("fb_dnn_adaptivepool averages each adaptive output block");

    const float input[16] = {
        1.0f, 2.0f, 3.0f, 4.0f,
        5.0f, 6.0f, 7.0f, 8.0f,
        9.0f, 10.0f, 11.0f, 12.0f,
        13.0f, 14.0f, 15.0f, 16.0f,
    };
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_dnn_adaptivepool(input, 1, 1, 4, 4, output, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_adaptivepool status");
    ASSERT_EQ_FLT(output[0], 3.5f, 1e-6f, "fb_dnn_adaptivepool elem0");
    ASSERT_EQ_FLT(output[1], 5.5f, 1e-6f, "fb_dnn_adaptivepool elem1");
    ASSERT_EQ_FLT(output[2], 11.5f, 1e-6f, "fb_dnn_adaptivepool elem2");
    ASSERT_EQ_FLT(output[3], 13.5f, 1e-6f, "fb_dnn_adaptivepool elem3");
}

static void test_fb_dnn_adaptivepool_invalid_args(void) {
    TEST_CASE("fb_dnn_adaptivepool rejects null buffers");

    const float input[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_adaptivepool(NULL, 1, 1, 1, 1, output, 1, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_adaptivepool rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_adaptivepool(input, 1, 1, 1, 1, NULL, 1, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_adaptivepool rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_adaptivepool basic");
    reset_test_stats();

    test_fb_dnn_adaptivepool_basic();
    test_fb_dnn_adaptivepool_invalid_args();

    print_test_summary("fb_dnn_adaptivepool basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}