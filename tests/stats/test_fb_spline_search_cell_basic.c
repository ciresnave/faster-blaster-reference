#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_search_cell_finds_expected_interval(void) {
    TEST_CASE("fb_spline_search_cell finds the expected knot interval");

    const float x[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    fb_spline_t *handle = NULL;
    int cell = -1;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 4, &handle), (int)FB_STATUS_SUCCESS, "create linear spline for search_cell");
    ASSERT_EQ_INT((int)fb_spline_search_cell(handle, 0.25f, &cell), (int)FB_STATUS_SUCCESS, "fb_spline_search_cell first interval status");
    ASSERT_EQ_INT(cell, 0, "fb_spline_search_cell first interval");
    ASSERT_EQ_INT((int)fb_spline_search_cell(handle, 1.50f, &cell), (int)FB_STATUS_SUCCESS, "fb_spline_search_cell middle interval status");
    ASSERT_EQ_INT(cell, 1, "fb_spline_search_cell middle interval");
    ASSERT_EQ_INT((int)fb_spline_search_cell(handle, 2.75f, &cell), (int)FB_STATUS_SUCCESS, "fb_spline_search_cell last interval status");
    ASSERT_EQ_INT(cell, 2, "fb_spline_search_cell last interval");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy search_cell spline");
}

static void test_fb_spline_search_cell_invalid_args(void) {
    TEST_CASE("fb_spline_search_cell rejects invalid arguments");

    const float x[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 4, &handle), (int)FB_STATUS_SUCCESS, "create linear spline for invalid search_cell");
    ASSERT_EQ_INT((int)fb_spline_search_cell(handle, 1.0f, NULL), (int)FB_STATUS_INVALID_ARG, "fb_spline_search_cell rejects null cell index");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy invalid search_cell spline");
}

int main(void) {
    TEST_SUITE("fb_spline_search_cell basic");
    reset_test_stats();

    test_fb_spline_search_cell_finds_expected_interval();
    test_fb_spline_search_cell_invalid_args();

    print_test_summary("fb_spline_search_cell basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}