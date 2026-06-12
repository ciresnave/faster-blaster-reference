#include "fb_lpgemm.h"
#include "test_common.h"

#include <stdint.h>

static void test_qgemm_int8_asymmetric_rejects_invalid_args(void) {
    TEST_CASE("fb_qgemm_int8_asymmetric rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)fb_qgemm_int8_asymmetric(0, 1, 1, a, b, c, 1.0f, 1.0f, 0, 0), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_int8_asymmetric zero-dimension status");
    ASSERT_EQ_INT((int)fb_qgemm_int8_asymmetric(1, 1, 1, NULL, b, c, 1.0f, 1.0f, 0, 0), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_int8_asymmetric null-a status");
}

static void test_qgemm_int8_asymmetric_matches_plain_int8_at_zero_points(void) {
    TEST_CASE("fb_qgemm_int8_asymmetric matches zero-point-free product");

    int8_t a[4] = {1, 2, 3, 4};
    int8_t b[4] = {5, 6, 7, 8};
    int32_t c[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_qgemm_int8_asymmetric(2, 2, 2, a, b, c, 1.0f, 1.0f, 0, 0), (int)FB_STATUS_SUCCESS,
                  "fb_qgemm_int8_asymmetric plain status");
    ASSERT_EQ_INT(c[0], 19, "fb_qgemm_int8_asymmetric c00");
    ASSERT_EQ_INT(c[1], 22, "fb_qgemm_int8_asymmetric c01");
    ASSERT_EQ_INT(c[2], 43, "fb_qgemm_int8_asymmetric c10");
    ASSERT_EQ_INT(c[3], 50, "fb_qgemm_int8_asymmetric c11");
}

static void test_qgemm_int8_asymmetric_applies_zero_points_and_scales(void) {
    TEST_CASE("fb_qgemm_int8_asymmetric applies zero points and scales");

    int8_t a[1] = {2};
    int8_t b[1] = {5};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)fb_qgemm_int8_asymmetric(1, 1, 1, a, b, c, 0.5f, 2.0f, 1, 2), (int)FB_STATUS_SUCCESS,
                  "fb_qgemm_int8_asymmetric scaled status");
    ASSERT_EQ_INT(c[0], 3, "fb_qgemm_int8_asymmetric scaled result");
}

int main(void) {
    TEST_SUITE("fb_qgemm_int8_asymmetric_basic");
    test_qgemm_int8_asymmetric_rejects_invalid_args();
    test_qgemm_int8_asymmetric_matches_plain_int8_at_zero_points();
    test_qgemm_int8_asymmetric_applies_zero_points_and_scales();
    print_test_summary("fb_qgemm_int8_asymmetric_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}