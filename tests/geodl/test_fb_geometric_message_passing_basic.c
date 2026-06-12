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

static void test_fb_geometric_message_passing_rejects_invalid_args(void) {
    TEST_CASE("fb_geometric_message_passing rejects invalid arguments");

    const float node_features[2] = {1.0f, 2.0f};
    const int edge_index[2] = {0, 1};
    const float edge_vectors[6] = {0.0f};
    const float edge_features[2] = {1.0f, 1.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_geometric_message_passing(2, 2, 1, 1,
                                                    NULL, edge_index, edge_vectors, edge_features, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_geometric_message_passing rejects null node features");
    ASSERT_EQ_INT((int)fb_geometric_message_passing(2, 2, 1, 1,
                                                    node_features, NULL, edge_vectors, edge_features, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_geometric_message_passing rejects null edge index");
    ASSERT_EQ_INT((int)fb_geometric_message_passing(2, 2, 1, 1,
                                                    node_features, edge_index, edge_vectors, NULL, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_geometric_message_passing rejects null edge features");
    ASSERT_EQ_INT((int)fb_geometric_message_passing(2, 2, 1, 1,
                                                    node_features, edge_index, edge_vectors, edge_features, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_geometric_message_passing rejects null output");
}

static void test_fb_geometric_message_passing_accumulates_weighted_source_features(void) {
    TEST_CASE("fb_geometric_message_passing accumulates weighted source features into each destination bucket");

    const float node_features[4] = {
        1.0f, 2.0f,
        3.0f, 4.0f
    };
    const int edge_index[4] = {0, 1, 1, 0};
    const float edge_vectors[12] = {
        1.0f, 0.0f, 0.0f,
        0.0f, 1.0f, 0.0f,
        -1.0f, 0.0f, 0.0f,
        0.0f, -1.0f, 0.0f
    };
    const float edge_features[4] = {0.5f, 7.0f, 2.0f, 9.0f};
    float output[4] = {8.0f, 8.0f, 8.0f, 8.0f};
    const float expected[4] = {
        21.5f, 29.0f,
        15.0f, 26.0f
    };

    ASSERT_EQ_INT((int)fb_geometric_message_passing(2, 4, 2, 1,
                                                    node_features, edge_index, edge_vectors, edge_features, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_geometric_message_passing status");
    assert_float_array_close(output, expected, 4, 1e-5f, "fb_geometric_message_passing output");
}

int main(void) {
    TEST_SUITE("fb_geometric_message_passing basic");
    reset_test_stats();

    test_fb_geometric_message_passing_rejects_invalid_args();
    test_fb_geometric_message_passing_accumulates_weighted_source_features();

    print_test_summary("fb_geometric_message_passing basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}