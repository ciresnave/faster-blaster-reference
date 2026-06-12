#include "fb_stats.h"
#include "test_common.h"

static void test_fb_dbscan_rejects_invalid_args(void) {
    TEST_SUITE("fb_dbscan basic");
    TEST_CASE("fb_dbscan rejects invalid arguments");

    const float X[4] = {0.0f, 0.1f, 5.0f, 5.1f};
    int labels[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_dbscan(NULL, 4, 1, 0.04f, 2, labels), (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan rejects null input");
    ASSERT_EQ_INT((int)fb_dbscan(X, 4, 1, 0.04f, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan rejects null labels");
    ASSERT_EQ_INT((int)fb_dbscan(X, 0, 1, 0.04f, 2, labels), (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_dbscan(X, 4, 0, 0.04f, 2, labels), (int)FB_STATUS_INVALID_ARG,
                  "fb_dbscan rejects nonpositive feature count");
}

static void test_fb_dbscan_finds_two_dense_clusters(void) {
    TEST_CASE("fb_dbscan finds two dense clusters");

    const float X[4] = {0.0f, 0.1f, 5.0f, 5.1f};
    int labels[4] = {0, 0, 0, 0};
    fb_status_t status = fb_dbscan(X, 4, 1, 0.04f, 2, labels);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dbscan status");
    ASSERT_TRUE(labels[0] >= 0, "dbscan first cluster assigned");
    ASSERT_TRUE(labels[2] >= 0, "dbscan second cluster assigned");
    ASSERT_EQ_INT(labels[0], labels[1], "dbscan first pair shares label");
    ASSERT_EQ_INT(labels[2], labels[3], "dbscan second pair shares label");
    ASSERT_TRUE(labels[0] != labels[2], "dbscan clusters differ");
}

int main(void) {
    reset_test_stats();
    test_fb_dbscan_rejects_invalid_args();
    test_fb_dbscan_finds_two_dense_clusters();
    print_test_summary("fb_dbscan basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}