#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_globalpool_basic(void) {
    TEST_CASE("fb_dnn_globalpool averages each channel independently");

    const float input[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_dnn_globalpool(input, 1, 2, 2, 2, output, 0);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_globalpool status");
    ASSERT_EQ_FLT(output[0], 2.5F, 1e-6F, "fb_dnn_globalpool channel 0");
    ASSERT_EQ_FLT(output[1], 6.5F, 1e-6F, "fb_dnn_globalpool channel 1");
}

static void test_fb_dnn_globalpool_invalid_args(void) {
    TEST_CASE("fb_dnn_globalpool rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_globalpool(NULL, 1, 1, 1, 1, output, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_globalpool rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_globalpool(input, 0, 1, 1, 1, output, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_globalpool rejects zero batch");
}

int main(void) {
    TEST_SUITE("fb_dnn_globalpool basic");
    reset_test_stats();

    test_fb_dnn_globalpool_basic();
    test_fb_dnn_globalpool_invalid_args();

    print_test_summary("fb_dnn_globalpool basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}