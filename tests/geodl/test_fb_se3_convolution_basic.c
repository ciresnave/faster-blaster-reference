#include "fb_geodl.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected,
                                     int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_se3_convolution_rejects_invalid_args(void) {
    TEST_CASE("fb_se3_convolution rejects invalid arguments");

    const float features_in[2] = {1.0f, 2.0f};
    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const int neighbors[2] = {0, 1};
    const float edge_attr[2] = {1.0f, 1.0f};
    const float weights[2] = {1.0f, 1.0f};
    float features_out[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_se3_convolution(2, 2, 1, 1, 1,
                                          NULL, positions, neighbors, edge_attr, weights, features_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_se3_convolution rejects null input features");
    ASSERT_EQ_INT((int)fb_se3_convolution(2, 2, 1, 1, 1,
                                          features_in, positions, NULL, edge_attr, weights, features_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_se3_convolution rejects null neighbors");
    ASSERT_EQ_INT((int)fb_se3_convolution(2, 2, 1, 1, 1,
                                          features_in, positions, neighbors, NULL, weights, features_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_se3_convolution rejects null edge attributes");
    ASSERT_EQ_INT((int)fb_se3_convolution(2, 2, 1, 1, 1,
                                          features_in, positions, neighbors, edge_attr, NULL, features_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_se3_convolution rejects null weights");
    ASSERT_EQ_INT((int)fb_se3_convolution(2, 2, 1, 1, 1,
                                          features_in, positions, neighbors, edge_attr, weights, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_se3_convolution rejects null output features");
}

static void test_fb_se3_convolution_accumulates_per_edge_weighted_messages(void) {
    TEST_CASE("fb_se3_convolution accumulates per-edge weighted messages into each destination bucket");

    const float features_in[4] = {
        1.0f, 2.0f,
        3.0f, 4.0f
    };
    const float positions[6] = {
        0.0f, 0.0f, 0.0f,
        1.0f, 0.0f, 0.0f
    };
    const int neighbors[4] = {0, 1, 1, 0};
    const float edge_attr[4] = {0.5f, 7.0f, 2.0f, 9.0f};
    const float weights[16] = {
        1.0f, 0.0f,
        0.0f, 1.0f,

        0.0f, 1.0f,
        1.0f, 0.0f,

        2.0f, 0.0f,
        0.0f, 1.0f,

        1.0f, 1.0f,
        -1.0f, 1.0f
    };
    float features_out[4] = {99.0f, 99.0f, 99.0f, 99.0f};
    const float expected[4] = {
        28.5f, 22.0f,
        39.0f, 17.0f
    };

    ASSERT_EQ_INT((int)fb_se3_convolution(2, 4, 2, 2, 1,
                                          features_in, positions, neighbors, edge_attr, weights, features_out),
                  (int)FB_STATUS_SUCCESS,
                  "fb_se3_convolution status");
    assert_float_array_close(features_out, expected, 4, 1e-5f, "fb_se3_convolution output");
}

static void test_fb_se3_convolution_skips_out_of_range_neighbors(void) {
    TEST_CASE("fb_se3_convolution skips edges whose source node is out of range");

    const float features_in[4] = {
        1.0f, 2.0f,
        3.0f, 4.0f
    };
    const float positions[6] = {
        0.0f, 0.0f, 0.0f,
        1.0f, 0.0f, 0.0f
    };
    const int neighbors[2] = {-1, 5};
    const float edge_attr[2] = {3.0f, 4.0f};
    const float weights[8] = {
        1.0f, 0.0f,
        0.0f, 1.0f,
        1.0f, 0.0f,
        0.0f, 1.0f
    };
    float features_out[4] = {7.0f, 8.0f, 9.0f, 10.0f};
    const float expected[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_se3_convolution(2, 2, 2, 2, 1,
                                          features_in, positions, neighbors, edge_attr, weights, features_out),
                  (int)FB_STATUS_SUCCESS,
                  "fb_se3_convolution invalid-neighbor status");
    assert_float_array_close(features_out, expected, 4, 1e-6f, "fb_se3_convolution invalid-neighbor output");
}

int main(void) {
    TEST_SUITE("fb_se3_convolution basic");
    reset_test_stats();

    test_fb_se3_convolution_rejects_invalid_args();
    test_fb_se3_convolution_accumulates_per_edge_weighted_messages();
    test_fb_se3_convolution_skips_out_of_range_neighbors();

    print_test_summary("fb_se3_convolution basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}