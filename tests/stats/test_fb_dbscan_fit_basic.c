#include "fb_stats.h"
#include "test_common.h"

static void test_fb_dbscan_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_dbscan_fit basic");
    TEST_CASE("fb_dbscan_fit rejects invalid arguments");

    const float data[4] = {0.0f, 0.6f, 5.0f, 5.6f};
    int labels[4] = {-7, -7, -7, -7};
    int n_clusters = -1;

    ASSERT_EQ_INT((int)fb_dbscan_fit(NULL, 4, 1, 0.5f, 2, labels, &n_clusters),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects null data");
    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 4, 1, 0.5f, 2, NULL, &n_clusters),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects null labels");
    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 4, 1, 0.5f, 2, labels, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects null cluster count");
    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 0, 1, 0.5f, 2, labels, &n_clusters),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 4, 0, 0.5f, 2, labels, &n_clusters),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects nonpositive feature count");
    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 4, 1, 0.0f, 2, labels, &n_clusters),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects nonpositive epsilon");
    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 4, 1, 0.5f, 0, labels, &n_clusters),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan_fit rejects nonpositive min_samples");
}

static void test_fb_dbscan_fit_squares_eps_before_delegating_and_counts_clusters(void) {
    TEST_CASE("fb_dbscan_fit squares epsilon before delegating and derives cluster count from labels");

    const float data[4] = {0.0f, 0.6f, 5.0f, 5.6f};
    int labels[4] = {-7, -7, -7, -7};
    int n_clusters = -1;

    ASSERT_EQ_INT((int)fb_dbscan_fit(data, 4, 1, 0.5f, 2, labels, &n_clusters),
                  (int)FB_STATUS_SUCCESS,
                  "fb_dbscan_fit status");
    ASSERT_EQ_INT(labels[0], -1, "fb_dbscan_fit labels first sample as noise when squared eps is too small");
    ASSERT_EQ_INT(labels[1], -1, "fb_dbscan_fit labels second sample as noise when squared eps is too small");
    ASSERT_EQ_INT(labels[2], -1, "fb_dbscan_fit labels third sample as noise when squared eps is too small");
    ASSERT_EQ_INT(labels[3], -1, "fb_dbscan_fit labels fourth sample as noise when squared eps is too small");
    ASSERT_EQ_INT(n_clusters, 0, "fb_dbscan_fit reports zero clusters for all-noise output");
}

int main(void) {
    reset_test_stats();
    test_fb_dbscan_fit_rejects_invalid_args();
    test_fb_dbscan_fit_squares_eps_before_delegating_and_counts_clusters();
    print_test_summary("fb_dbscan_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}