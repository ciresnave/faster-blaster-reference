#include "fb_stats.h"
#include "test_common.h"

static void test_fb_kmeans_inertia_accumulates_squared_cluster_error(void) {
    TEST_CASE("fb_kmeans_inertia accumulates squared distances to centroids");

    const float data[4] = {0.0f, 1.0f, 9.0f, 10.0f};
    const float centroids[2] = {0.5f, 9.5f};
    const int labels[4] = {0, 0, 1, 1};
    float inertia = 0.0f;

    fb_status_t status = fb_kmeans_inertia(data, centroids, labels, 4, 1, 2, &inertia);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_kmeans_inertia status");
    ASSERT_EQ_FLT(inertia, 1.0f, 1e-6f, "fb_kmeans_inertia output");
}

static void test_fb_kmeans_inertia_invalid_args(void) {
    TEST_CASE("fb_kmeans_inertia rejects invalid arguments");

    const float data[4] = {0.0f, 1.0f, 9.0f, 10.0f};
    const float centroids[2] = {0.5f, 9.5f};
    const int labels[4] = {0, 0, 1, 1};

    ASSERT_EQ_INT((int)fb_kmeans_inertia(data, centroids, labels, 4, 1, 2, NULL), (int)FB_STATUS_INVALID_ARG, "fb_kmeans_inertia rejects null output");
}

int main(void) {
    TEST_SUITE("fb_kmeans_inertia basic");
    reset_test_stats();

    test_fb_kmeans_inertia_accumulates_squared_cluster_error();
    test_fb_kmeans_inertia_invalid_args();

    print_test_summary("fb_kmeans_inertia basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}