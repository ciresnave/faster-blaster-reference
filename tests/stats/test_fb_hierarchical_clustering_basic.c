#include "fb_stats.h"
#include "test_common.h"

static void test_fb_hierarchical_clustering_rejects_invalid_args(void) {
    TEST_SUITE("fb_hierarchical_clustering basic");
    TEST_CASE("fb_hierarchical_clustering rejects invalid arguments");

    const float X[4] = {0.0f, 0.2f, 10.0f, 10.2f};
    int labels[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_hierarchical_clustering(NULL, 4, 1, labels, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_clustering rejects null input");
    ASSERT_EQ_INT((int)fb_hierarchical_clustering(X, 4, 1, NULL, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_clustering rejects null labels");
    ASSERT_EQ_INT((int)fb_hierarchical_clustering(X, 0, 1, labels, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_clustering rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_hierarchical_clustering(X, 4, 0, labels, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_clustering rejects nonpositive feature count");
    ASSERT_EQ_INT((int)fb_hierarchical_clustering(X, 4, 1, labels, 0), (int)FB_STATUS_INVALID_ARG,
                  "fb_hierarchical_clustering rejects nonpositive cluster count");
}

static void test_fb_hierarchical_clustering_merges_the_closest_pairs(void) {
    TEST_CASE("fb_hierarchical_clustering merges the closest pairs");

    const float X[4] = {0.0f, 0.2f, 10.0f, 10.2f};
    int labels[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_hierarchical_clustering(X, 4, 1, labels, 2), (int)FB_STATUS_SUCCESS,
                  "fb_hierarchical_clustering status");
    ASSERT_EQ_INT(labels[0], labels[1], "hierarchical first pair shares label");
    ASSERT_EQ_INT(labels[2], labels[3], "hierarchical second pair shares label");
    ASSERT_TRUE(labels[0] != labels[2], "hierarchical clusters differ");
}

int main(void) {
    reset_test_stats();
    test_fb_hierarchical_clustering_rejects_invalid_args();
    test_fb_hierarchical_clustering_merges_the_closest_pairs();
    print_test_summary("fb_hierarchical_clustering basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}