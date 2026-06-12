#include "fb_stats.h"
#include "test_common.h"

static void test_fb_hierarchical_cut_rejects_invalid_args(void) {
    TEST_SUITE("fb_hierarchical_cut basic");
    TEST_CASE("fb_hierarchical_cut rejects invalid arguments");

    const float distance_matrix[16] = {
        0.0f, 1.0f, 9.0f, 10.0f,
        1.0f, 0.0f, 8.0f, 9.0f,
        9.0f, 8.0f, 0.0f, 1.0f,
        10.0f, 9.0f, 1.0f, 0.0f
    };
    int labels[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_hierarchical_cut(NULL, 4, 2, labels),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_cut rejects null distance matrix");
    ASSERT_EQ_INT((int)fb_hierarchical_cut(distance_matrix, 4, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_cut rejects null labels");
    ASSERT_EQ_INT((int)fb_hierarchical_cut(distance_matrix, 0, 2, labels),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_cut rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_hierarchical_cut(distance_matrix, 4, 0, labels),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_cut rejects nonpositive cluster count");
    ASSERT_EQ_INT((int)fb_hierarchical_cut(distance_matrix, 4, 5, labels),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_cut rejects requesting more clusters than samples");
}

static void test_fb_hierarchical_cut_recovers_the_nearest_pair_partition(void) {
    TEST_CASE("fb_hierarchical_cut recovers the nearest-pair partition from a distance matrix");

    const float distance_matrix[16] = {
        0.0f, 1.0f, 9.0f, 10.0f,
        1.0f, 0.0f, 8.0f, 9.0f,
        9.0f, 8.0f, 0.0f, 1.0f,
        10.0f, 9.0f, 1.0f, 0.0f
    };
    int labels[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_hierarchical_cut(distance_matrix, 4, 2, labels),
                  (int)FB_STATUS_SUCCESS,
                  "fb_hierarchical_cut status");
    ASSERT_EQ_INT(labels[0], labels[1], "fb_hierarchical_cut first pair shares a label");
    ASSERT_EQ_INT(labels[2], labels[3], "fb_hierarchical_cut second pair shares a label");
    ASSERT_TRUE(labels[0] != labels[2], "fb_hierarchical_cut assigns different labels to the two groups");
}

int main(void) {
    reset_test_stats();
    test_fb_hierarchical_cut_rejects_invalid_args();
    test_fb_hierarchical_cut_recovers_the_nearest_pair_partition();
    print_test_summary("fb_hierarchical_cut basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}