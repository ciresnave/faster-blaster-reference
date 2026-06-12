#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_kmeans_fit_separates_two_clusters(void) {
    TEST_CASE("fb_kmeans_fit separates a one-dimensional two-cluster dataset");

    const float data[4] = {0.0f, 0.1f, 10.0f, 10.1f};
    const int expected_labels[4] = {0, 0, 1, 1};
    const float expected_centroids[2] = {0.05f, 10.05f};
    float centroids[2] = {0.0f, 0.0f};
    int labels[4] = {-1, -1, -1, -1};

    fb_status_t status = fb_kmeans_fit(data, 4, 1, 2, 5, centroids, labels);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_kmeans_fit status");
    assert_int_array_equal(labels, expected_labels, 4, "fb_kmeans_fit labels");
    assert_float_array_close(centroids, expected_centroids, 2, 1e-5f, "fb_kmeans_fit centroids");
}

static void test_fb_kmeans_fit_invalid_args(void) {
    TEST_CASE("fb_kmeans_fit rejects invalid arguments");

    const float data[4] = {0.0f, 0.1f, 10.0f, 10.1f};
    int labels[4] = {-1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_kmeans_fit(data, 4, 1, 2, 5, NULL, labels), (int)FB_STATUS_INVALID_ARG, "fb_kmeans_fit rejects null centroids");
}

int main(void) {
    TEST_SUITE("fb_kmeans_fit basic");
    reset_test_stats();

    test_fb_kmeans_fit_separates_two_clusters();
    test_fb_kmeans_fit_invalid_args();

    print_test_summary("fb_kmeans_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}