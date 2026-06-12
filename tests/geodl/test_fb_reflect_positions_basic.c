#include "fb_geodl.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected,
                                     int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_reflect_positions_reflects_across_yz_plane(void) {
    TEST_CASE("fb_reflect_positions mirrors points across the plane orthogonal to the supplied normal");

    const float positions[6] = {
        1.0f, 2.0f, -3.0f,
        -4.0f, 0.5f, 6.0f
    };
    const float plane_normal[3] = {2.0f, 0.0f, 0.0f};
    const float expected[6] = {
        -1.0f, 2.0f, -3.0f,
        4.0f, 0.5f, 6.0f
    };
    float reflected[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_reflect_positions(positions, 2, plane_normal, reflected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_reflect_positions status");
    assert_float_array_close(reflected, expected, 6, 1e-6f, "fb_reflect_positions output");
}

static void test_fb_reflect_positions_invalid_args(void) {
    TEST_CASE("fb_reflect_positions rejects invalid arguments");

    const float positions[3] = {1.0f, 2.0f, 3.0f};
    const float plane_normal[3] = {1.0f, 0.0f, 0.0f};
    float reflected[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_reflect_positions(NULL, 1, plane_normal, reflected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reflect_positions rejects NULL positions");
    ASSERT_EQ_INT((int)fb_reflect_positions(positions, 1, NULL, reflected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reflect_positions rejects NULL normal");
    ASSERT_EQ_INT((int)fb_reflect_positions(positions, 1, plane_normal, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reflect_positions rejects NULL output");
    ASSERT_EQ_INT((int)fb_reflect_positions(positions, 0, plane_normal, reflected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reflect_positions rejects non-positive atom count");
}

int main(void) {
    TEST_SUITE("fb_reflect_positions basic");
    reset_test_stats();

    test_fb_reflect_positions_reflects_across_yz_plane();
    test_fb_reflect_positions_invalid_args();

    print_test_summary("fb_reflect_positions basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}