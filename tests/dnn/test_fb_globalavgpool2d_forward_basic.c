#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_globalavgpool2d_forward(const float *input, float *output,
                                              int batch, int channels,
                                              int height, int width);

static void test_fb_globalavgpool2d_forward_basic(void) {
    TEST_CASE("fb_globalavgpool2d_forward averages each channel independently");

    const float input[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_globalavgpool2d_forward(input, output, 1, 2, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_globalavgpool2d_forward status");
    ASSERT_EQ_FLT(output[0], 2.5F, 1e-6F, "globalavgpool channel 0");
    ASSERT_EQ_FLT(output[1], 6.5F, 1e-6F, "globalavgpool channel 1");
}

static void test_fb_globalavgpool2d_forward_multi_batch(void) {
    TEST_CASE("fb_globalavgpool2d_forward handles multiple batches correctly");

    const float input[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_globalavgpool2d_forward(input, output, 2, 1, 1, 3);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_globalavgpool2d_forward multi-batch status");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-6F, "globalavgpool batch 0");
    ASSERT_EQ_FLT(output[1], 5.0F, 1e-6F, "globalavgpool batch 1");
}

static void test_fb_globalavgpool2d_forward_invalid_args(void) {
    TEST_CASE("fb_globalavgpool2d_forward rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_globalavgpool2d_forward(NULL, output, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "globalavgpool rejects null input");
    ASSERT_EQ_INT((int)fb_globalavgpool2d_forward(input, NULL, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "globalavgpool rejects null output");
    ASSERT_EQ_INT((int)fb_globalavgpool2d_forward(input, output, 0, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "globalavgpool rejects zero batch");
    ASSERT_EQ_INT((int)fb_globalavgpool2d_forward(input, output, 1, 0, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "globalavgpool rejects zero channels");
}

int main(void) {
    TEST_SUITE("fb_globalavgpool2d_forward basic");
    reset_test_stats();

    test_fb_globalavgpool2d_forward_basic();
    test_fb_globalavgpool2d_forward_multi_batch();
    test_fb_globalavgpool2d_forward_invalid_args();

    print_test_summary("fb_globalavgpool2d_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
