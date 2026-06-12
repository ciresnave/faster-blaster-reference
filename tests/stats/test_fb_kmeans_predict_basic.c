#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_kmeans_predict_assigns_nearest_centroid(void) {
    TEST_CASE("fb_kmeans_predict assigns each sample to its nearest centroid");

    const float data[2] = {0.2f, 9.8f};
    const float centroids[2] = {0.0f, 10.0f};
    const int expected[2] = {0, 1};
    int labels[2] = {-1, -1};

    fb_status_t status = fb_kmeans_predict(data, centroids, 2, 1, 2, labels);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_kmeans_predict status");
    assert_int_array_equal(labels, expected, 2, "fb_kmeans_predict output");
}

static void test_fb_kmeans_predict_invalid_args(void) {
    TEST_CASE("fb_kmeans_predict rejects invalid arguments");

    const float data[2] = {0.2f, 9.8f};
    const float centroids[2] = {0.0f, 10.0f};

    ASSERT_EQ_INT((int)fb_kmeans_predict(data, centroids, 2, 1, 2, NULL), (int)FB_STATUS_INVALID_ARG, "fb_kmeans_predict rejects null labels");
}

int main(void) {
    TEST_SUITE("fb_kmeans_predict basic");
    reset_test_stats();

    test_fb_kmeans_predict_assigns_nearest_centroid();
    test_fb_kmeans_predict_invalid_args();

    print_test_summary("fb_kmeans_predict basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}