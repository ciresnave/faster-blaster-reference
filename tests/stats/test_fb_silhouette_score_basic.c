#include "fb_stats.h"
#include "test_common.h"

static void test_fb_silhouette_score_is_high_for_well_separated_clusters(void) {
    TEST_CASE("fb_silhouette_score is high for clearly separated one-dimensional clusters");

    const float data[4] = {0.0f, 0.2f, 10.0f, 10.2f};
    const int labels[4] = {0, 0, 1, 1};
    float score = 0.0f;

    ASSERT_EQ_INT((int)fb_silhouette_score(data, labels, 4, 1, &score),
                  (int)FB_STATUS_SUCCESS,
                  "fb_silhouette_score status");
    ASSERT_TRUE(score > 0.95f, "fb_silhouette_score reports strong separation");
    ASSERT_TRUE(score <= 1.0f, "fb_silhouette_score stays within valid range");
}

static void test_fb_silhouette_score_invalid_args(void) {
    TEST_CASE("fb_silhouette_score rejects invalid arguments");

    const float data[1] = {0.0f};
    const int labels[1] = {0};
    float score = 0.0f;

    ASSERT_EQ_INT((int)fb_silhouette_score(data, labels, 1, 1, &score),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_silhouette_score rejects singleton datasets");
}

int main(void) {
    TEST_SUITE("fb_silhouette_score basic");
    reset_test_stats();

    test_fb_silhouette_score_is_high_for_well_separated_clusters();
    test_fb_silhouette_score_invalid_args();

    print_test_summary("fb_silhouette_score basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}