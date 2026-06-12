#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_spherical_to_cartesian_rejects_invalid_args(void) {
    TEST_CASE("fb_spherical_to_cartesian rejects invalid arguments");

    const float y_lm[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    float cartesian[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_spherical_to_cartesian(NULL, 1, cartesian),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_to_cartesian rejects null input");
    ASSERT_EQ_INT((int)fb_spherical_to_cartesian(y_lm, -1, cartesian),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_to_cartesian rejects negative l_max");
    ASSERT_EQ_INT((int)fb_spherical_to_cartesian(y_lm, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_to_cartesian rejects null output");
}

static void test_fb_spherical_to_cartesian_maps_l1_components_to_cartesian_axes(void) {
    TEST_CASE("fb_spherical_to_cartesian maps l=1 spherical components to Cartesian axes");

    const float y_lm[4] = {0.25f, 1.0f, 2.0f, 3.0f};
    float cartesian[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_spherical_to_cartesian(y_lm, 1, cartesian),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spherical_to_cartesian l=1 status");
    ASSERT_EQ_FLT(cartesian[0], 2.82842712f, 1e-5f, "fb_spherical_to_cartesian x");
    ASSERT_EQ_FLT(cartesian[1], 1.0f, 1e-6f, "fb_spherical_to_cartesian y");
    ASSERT_EQ_FLT(cartesian[2], 2.0f, 1e-6f, "fb_spherical_to_cartesian z");
}

static void test_fb_spherical_to_cartesian_returns_scalar_for_l0(void) {
    TEST_CASE("fb_spherical_to_cartesian returns the scalar unchanged for l=0");

    const float y_lm[1] = {0.75f};
    float cartesian[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_spherical_to_cartesian(y_lm, 0, cartesian),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spherical_to_cartesian l=0 status");
    ASSERT_EQ_FLT(cartesian[0], 0.75f, 1e-6f, "fb_spherical_to_cartesian scalar");
}

int main(void) {
    TEST_SUITE("fb_spherical_to_cartesian basic");
    reset_test_stats();

    test_fb_spherical_to_cartesian_rejects_invalid_args();
    test_fb_spherical_to_cartesian_maps_l1_components_to_cartesian_axes();
    test_fb_spherical_to_cartesian_returns_scalar_for_l0();

    print_test_summary("fb_spherical_to_cartesian basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}