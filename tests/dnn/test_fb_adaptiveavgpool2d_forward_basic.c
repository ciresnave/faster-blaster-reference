#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_adaptiveavgpool2d_forward(const float *input, float *output,
                                                int batch, int channels,
                                                int in_h, int in_w,
                                                int out_h, int out_w);

static void test_fb_adaptiveavgpool2d_forward_basic(void) {
    TEST_CASE("fb_adaptiveavgpool2d_forward averages each adaptive output block");

    const float input[16] = {
        1.0f, 2.0f, 3.0f, 4.0f,
        5.0f, 6.0f, 7.0f, 8.0f,
        9.0f, 10.0f, 11.0f, 12.0f,
        13.0f, 14.0f, 15.0f, 16.0f,
    };
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_adaptiveavgpool2d_forward(input, output, 1, 1, 4, 4, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_adaptiveavgpool2d_forward status");
    ASSERT_EQ_FLT(output[0], 3.5f, 1e-6f, "adaptive avgpool elem0");
    ASSERT_EQ_FLT(output[1], 5.5f, 1e-6f, "adaptive avgpool elem1");
    ASSERT_EQ_FLT(output[2], 11.5f, 1e-6f, "adaptive avgpool elem2");
    ASSERT_EQ_FLT(output[3], 13.5f, 1e-6f, "adaptive avgpool elem3");
}

static void test_fb_adaptiveavgpool2d_forward_invalid_args(void) {
    TEST_CASE("fb_adaptiveavgpool2d_forward rejects null buffers");

    const float input[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_adaptiveavgpool2d_forward(NULL, output, 1, 1, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_adaptiveavgpool2d_forward rejects null input");
    ASSERT_EQ_INT((int)fb_adaptiveavgpool2d_forward(input, NULL, 1, 1, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_adaptiveavgpool2d_forward rejects null output");
}

int main(void) {
    TEST_SUITE("fb_adaptiveavgpool2d_forward basic");
    reset_test_stats();

    test_fb_adaptiveavgpool2d_forward_basic();
    test_fb_adaptiveavgpool2d_forward_invalid_args();

    print_test_summary("fb_adaptiveavgpool2d_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}