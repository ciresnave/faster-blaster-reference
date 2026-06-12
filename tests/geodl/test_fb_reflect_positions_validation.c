#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_reflect_positions_reflects_along_supplied_normal(void) {
    TEST_CASE("fb_reflect_positions reflects a point across the plane orthogonal to the supplied normal");

    const float positions[3] = {2.0f, 1.0f, -1.0f};
    const float plane_normal[3] = {1.0f, 0.0f, 0.0f};
    float reflected[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_reflect_positions(positions, 1, plane_normal, reflected),
                  (int)FB_STATUS_SUCCESS,
                  "fb_reflect_positions validation status");
    ASSERT_EQ_FLT(reflected[0], -2.0f, 1e-6f, "fb_reflect_positions validation x");
    ASSERT_EQ_FLT(reflected[1], 1.0f, 1e-6f, "fb_reflect_positions validation y");
    ASSERT_EQ_FLT(reflected[2], -1.0f, 1e-6f, "fb_reflect_positions validation z");
}

int main(void) {
    TEST_SUITE("fb_reflect_positions validation");
    reset_test_stats();

    test_fb_reflect_positions_reflects_along_supplied_normal();

    print_test_summary("fb_reflect_positions validation");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}