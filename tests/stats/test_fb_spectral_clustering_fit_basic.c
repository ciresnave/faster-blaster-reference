#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spectral_clustering_fit_separates_two_clusters(void) {
    TEST_CASE("fb_spectral_clustering_fit separates a simple two-cluster dataset");

    const float data[10] = {0.0f, 0.0f,
                            0.1f, 0.0f,
                            0.0f, 0.1f,
                            10.0f, 10.0f,
                            10.1f, 10.0f};
    int labels[5] = {-1, -1, -1, -1, -1};

    fb_status_t status = fb_spectral_clustering_fit(data, 5, 2, 2, 1.0f, 20, labels);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_spectral_clustering_fit status");
    ASSERT_EQ_INT(labels[0], labels[1], "fb_spectral_clustering_fit groups first cluster");
    ASSERT_EQ_INT(labels[0], labels[2], "fb_spectral_clustering_fit groups nearby origin points");
    ASSERT_TRUE(labels[3] == labels[4], "fb_spectral_clustering_fit groups far cluster");
    ASSERT_TRUE(labels[0] != labels[3], "fb_spectral_clustering_fit separates the two clusters");
}

static void test_fb_spectral_clustering_fit_rejects_invalid_args(void) {
    TEST_CASE("fb_spectral_clustering_fit rejects invalid arguments");

    const float data[10] = {0.0f, 0.0f,
                            0.1f, 0.0f,
                            0.0f, 0.1f,
                            10.0f, 10.0f,
                            10.1f, 10.0f};
    int labels[5] = {-1, -1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_spectral_clustering_fit(NULL, 5, 2, 2, 1.0f, 20, labels),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spectral_clustering_fit rejects null data");
    ASSERT_EQ_INT((int)fb_spectral_clustering_fit(data, 5, 2, 2, 1.0f, 20, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spectral_clustering_fit rejects null labels");
}

int main(void) {
    TEST_SUITE("fb_spectral_clustering_fit basic");
    reset_test_stats();

    test_fb_spectral_clustering_fit_separates_two_clusters();
    test_fb_spectral_clustering_fit_rejects_invalid_args();

    print_test_summary("fb_spectral_clustering_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}