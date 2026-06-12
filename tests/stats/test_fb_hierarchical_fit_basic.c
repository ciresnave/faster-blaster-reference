#include "fb_stats.h"
#include "test_common.h"

static void test_fb_hierarchical_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_hierarchical_fit basic");
    TEST_CASE("fb_hierarchical_fit rejects invalid arguments");

    const float data[3] = {0.0f, 3.0f, 4.0f};
    float distance_matrix[9] = {0.0f};

    ASSERT_EQ_INT((int)fb_hierarchical_fit(NULL, 3, 1, 0, distance_matrix),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_fit rejects null data");
    ASSERT_EQ_INT((int)fb_hierarchical_fit(data, 3, 1, 0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_fit rejects null distance matrix");
    ASSERT_EQ_INT((int)fb_hierarchical_fit(data, 0, 1, 0, distance_matrix),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_fit rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_hierarchical_fit(data, 3, 0, 0, distance_matrix),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_fit rejects nonpositive feature count");
}

static void test_fb_hierarchical_fit_emits_euclidean_distances_and_ignores_linkage_type(void) {
    TEST_CASE("fb_hierarchical_fit emits Euclidean distances and ignores linkage type");

    const float data[3] = {0.0f, 3.0f, 4.0f};
    float distance_matrix[9] = {0.0f};

    ASSERT_EQ_INT((int)fb_hierarchical_fit(data, 3, 1, 7, distance_matrix),
                  (int)FB_STATUS_SUCCESS,
                  "fb_hierarchical_fit status");

    ASSERT_EQ_FLT(distance_matrix[0], 0.0f, 1e-6f, "fb_hierarchical_fit d[0,0]");
    ASSERT_EQ_FLT(distance_matrix[1], 3.0f, 1e-6f, "fb_hierarchical_fit d[0,1]");
    ASSERT_EQ_FLT(distance_matrix[2], 4.0f, 1e-6f, "fb_hierarchical_fit d[0,2]");
    ASSERT_EQ_FLT(distance_matrix[3], 3.0f, 1e-6f, "fb_hierarchical_fit d[1,0]");
    ASSERT_EQ_FLT(distance_matrix[4], 0.0f, 1e-6f, "fb_hierarchical_fit d[1,1]");
    ASSERT_EQ_FLT(distance_matrix[5], 1.0f, 1e-6f, "fb_hierarchical_fit d[1,2]");
    ASSERT_EQ_FLT(distance_matrix[6], 4.0f, 1e-6f, "fb_hierarchical_fit d[2,0]");
    ASSERT_EQ_FLT(distance_matrix[7], 1.0f, 1e-6f, "fb_hierarchical_fit d[2,1]");
    ASSERT_EQ_FLT(distance_matrix[8], 0.0f, 1e-6f, "fb_hierarchical_fit d[2,2]");
}

int main(void) {
    reset_test_stats();
    test_fb_hierarchical_fit_rejects_invalid_args();
    test_fb_hierarchical_fit_emits_euclidean_distances_and_ignores_linkage_type();
    print_test_summary("fb_hierarchical_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}