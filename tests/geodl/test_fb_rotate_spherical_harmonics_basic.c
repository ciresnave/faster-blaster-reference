#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_rotate_spherical_harmonics_rejects_invalid_args(void) {
    TEST_CASE("fb_rotate_spherical_harmonics rejects invalid arguments");

    const float y_lm[3] = {1.0f, 2.0f, 3.0f};
    float rotated[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_rotate_spherical_harmonics(NULL, 1, 0.0f, 0.0f, 0.0f, rotated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_rotate_spherical_harmonics rejects null input");
    ASSERT_EQ_INT((int)fb_rotate_spherical_harmonics(y_lm, -1, 0.0f, 0.0f, 0.0f, rotated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_rotate_spherical_harmonics rejects negative l");
    ASSERT_EQ_INT((int)fb_rotate_spherical_harmonics(y_lm, 1, 0.0f, 0.0f, 0.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_rotate_spherical_harmonics rejects null output");
}

static void test_fb_rotate_spherical_harmonics_leaves_l0_scalar_unchanged(void) {
    TEST_CASE("fb_rotate_spherical_harmonics leaves the l=0 scalar unchanged");

    const float y_lm[1] = {2.5f};
    float rotated[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_rotate_spherical_harmonics(y_lm, 0, 0.3f, 0.8f, -0.1f, rotated),
                  (int)FB_STATUS_SUCCESS,
                  "fb_rotate_spherical_harmonics l=0 status");
    ASSERT_EQ_FLT(rotated[0], 2.5f, 1e-6f, "fb_rotate_spherical_harmonics l=0 value");
}

static void test_fb_rotate_spherical_harmonics_returns_identity_for_zero_angles(void) {
    TEST_CASE("fb_rotate_spherical_harmonics returns the identity for zero Euler angles");

    const float y_lm[3] = {1.0f, -2.0f, 3.0f};
    float rotated[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_rotate_spherical_harmonics(y_lm, 1, 0.0f, 0.0f, 0.0f, rotated),
                  (int)FB_STATUS_SUCCESS,
                  "fb_rotate_spherical_harmonics identity status");
    ASSERT_EQ_FLT(rotated[0], 1.0f, 1e-6f, "fb_rotate_spherical_harmonics identity[0]");
    ASSERT_EQ_FLT(rotated[1], -2.0f, 1e-6f, "fb_rotate_spherical_harmonics identity[1]");
    ASSERT_EQ_FLT(rotated[2], 3.0f, 1e-6f, "fb_rotate_spherical_harmonics identity[2]");
}

static void test_fb_rotate_spherical_harmonics_matches_known_l1_rotation(void) {
    TEST_CASE("fb_rotate_spherical_harmonics matches a known l=1 beta=pi/2 rotation");

    const float y_lm[3] = {1.0f, 0.0f, -1.0f};
    float rotated[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_rotate_spherical_harmonics(y_lm, 1, 0.0f, 1.5707963268f, 0.0f, rotated),
                  (int)FB_STATUS_SUCCESS,
                  "fb_rotate_spherical_harmonics quarter-turn status");
    ASSERT_EQ_FLT(rotated[0], 0.0f, 1e-5f, "fb_rotate_spherical_harmonics quarter-turn[0]");
    ASSERT_EQ_FLT(rotated[1], 1.4142135624f, 1e-5f, "fb_rotate_spherical_harmonics quarter-turn[1]");
    ASSERT_EQ_FLT(rotated[2], 0.0f, 1e-5f, "fb_rotate_spherical_harmonics quarter-turn[2]");
}

int main(void) {
    TEST_SUITE("fb_rotate_spherical_harmonics basic");
    reset_test_stats();

    test_fb_rotate_spherical_harmonics_rejects_invalid_args();
    test_fb_rotate_spherical_harmonics_leaves_l0_scalar_unchanged();
    test_fb_rotate_spherical_harmonics_returns_identity_for_zero_angles();
    test_fb_rotate_spherical_harmonics_matches_known_l1_rotation();

    print_test_summary("fb_rotate_spherical_harmonics basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}