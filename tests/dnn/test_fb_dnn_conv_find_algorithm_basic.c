#include "fb_dnn.h"
#include "test_common.h"

static fb_dnn_conv_desc_t make_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 1,
        .width = 1,
        .out_channels = 1,
        .kernel_h = 1,
        .kernel_w = 1,
        .pad_h = 0,
        .pad_w = 0,
        .stride_h = 1,
        .stride_w = 1,
        .dilation_h = 1,
        .dilation_w = 1,
        .groups = 1
    };

    return desc;
}

static void test_fb_dnn_conv_find_algorithm_returns_default_id(void) {
    TEST_CASE("fb_dnn_conv_find_algorithm reports the default algorithm id");

    fb_dnn_conv_desc_t desc = make_desc();
    int algorithm_id = -1;

    fb_status_t status = fb_dnn_conv_find_algorithm(&desc, &algorithm_id);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv_find_algorithm status");
    ASSERT_EQ_INT(algorithm_id, 0, "fb_dnn_conv_find_algorithm algorithm id");
}

static void test_fb_dnn_conv_find_algorithm_invalid_args(void) {
    TEST_CASE("fb_dnn_conv_find_algorithm rejects invalid arguments");

    fb_dnn_conv_desc_t desc = make_desc();
    int algorithm_id = -1;

    ASSERT_EQ_INT((int)fb_dnn_conv_find_algorithm(NULL, &algorithm_id),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_find_algorithm rejects null descriptor");
    ASSERT_EQ_INT((int)fb_dnn_conv_find_algorithm(&desc, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_find_algorithm rejects null algorithm id");
}

int main(void) {
    TEST_SUITE("fb_dnn_conv_find_algorithm basic");
    reset_test_stats();

    test_fb_dnn_conv_find_algorithm_returns_default_id();
    test_fb_dnn_conv_find_algorithm_invalid_args();

    print_test_summary("fb_dnn_conv_find_algorithm basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}