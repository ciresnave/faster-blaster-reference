#include "fb_stats.h"
#include "test_common.h"

static void test_fb_agglomerative_fit_merges_closest_pairs(void) {
    TEST_CASE("fb_agglomerative_fit merges the closest one-dimensional pairs");

    const float data[4] = {0.0f, 0.2f, 10.0f, 10.2f};
    int labels[4] = {-1, -1, -1, -1};

    fb_status_t status = fb_agglomerative_fit(data, 4, 1, 2, 0, labels);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_agglomerative_fit status");
    ASSERT_EQ_INT(labels[0], labels[1], "fb_agglomerative_fit first pair share label");
    ASSERT_EQ_INT(labels[2], labels[3], "fb_agglomerative_fit second pair share label");
    ASSERT_TRUE(labels[0] != labels[2], "fb_agglomerative_fit clusters differ");
}

static void test_fb_agglomerative_fit_invalid_args(void) {
    TEST_CASE("fb_agglomerative_fit rejects invalid arguments");

    const float data[4] = {0.0f, 0.2f, 10.0f, 10.2f};

    ASSERT_EQ_INT((int)fb_agglomerative_fit(data, 4, 1, 2, 0, NULL), (int)FB_STATUS_INVALID_ARG, "fb_agglomerative_fit rejects null labels");
}

int main(void) {
    TEST_SUITE("fb_agglomerative_fit basic");
    reset_test_stats();

    test_fb_agglomerative_fit_merges_closest_pairs();
    test_fb_agglomerative_fit_invalid_args();

    print_test_summary("fb_agglomerative_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}