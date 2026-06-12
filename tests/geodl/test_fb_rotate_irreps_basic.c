#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_rotate_irreps_rejects_invalid_args(void) {
    TEST_CASE("fb_rotate_irreps rejects invalid arguments");

    const float features[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float rotation[9] = {
        1.0f, 0.0f, 0.0f,
        0.0f, 1.0f, 0.0f,
        0.0f, 0.0f, 1.0f
    };
    float rotated[4] = {0.0f};

    ASSERT_EQ_INT((int)fb_rotate_irreps(NULL, 1, 1, rotation, rotated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_rotate_irreps rejects null features");
    ASSERT_EQ_INT((int)fb_rotate_irreps(features, 1, 1, NULL, rotated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_rotate_irreps rejects null rotation matrix");
    ASSERT_EQ_INT((int)fb_rotate_irreps(features, 1, 1, rotation, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_rotate_irreps rejects null output");
}

static void test_fb_rotate_irreps_leaves_scalar_channels_invariant(void) {
    TEST_CASE("fb_rotate_irreps leaves scalar channels invariant for l_max=0");

    const float features[2] = {1.5f, -2.5f};
    const float rotation[9] = {
        0.0f, -1.0f, 0.0f,
        1.0f, 0.0f, 0.0f,
        0.0f, 0.0f, 1.0f
    };
    float rotated[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_rotate_irreps(features, 0, 2, rotation, rotated),
                  (int)FB_STATUS_SUCCESS,
                  "fb_rotate_irreps l=0 status");
    ASSERT_EQ_FLT(rotated[0], 1.5f, 1e-6f, "fb_rotate_irreps scalar channel 0");
    ASSERT_EQ_FLT(rotated[1], -2.5f, 1e-6f, "fb_rotate_irreps scalar channel 1");
}

static void test_fb_rotate_irreps_rotates_the_l1_block_for_each_channel(void) {
    TEST_CASE("fb_rotate_irreps rotates the l=1 block for each channel");

    const float features[4] = {7.0f, 10.0f, 20.0f, 30.0f};
    const float rotation[9] = {
        0.0f, -1.0f, 0.0f,
        1.0f, 0.0f, 0.0f,
        0.0f, 0.0f, 1.0f
    };
    float rotated[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_rotate_irreps(features, 1, 1, rotation, rotated),
                  (int)FB_STATUS_SUCCESS,
                  "fb_rotate_irreps l=1 status");
    ASSERT_EQ_FLT(rotated[0], 7.0f, 1e-6f, "fb_rotate_irreps scalar block");
    ASSERT_EQ_FLT(rotated[1], -20.0f, 1e-6f, "fb_rotate_irreps rotated x");
    ASSERT_EQ_FLT(rotated[2], 10.0f, 1e-6f, "fb_rotate_irreps rotated y");
    ASSERT_EQ_FLT(rotated[3], 30.0f, 1e-6f, "fb_rotate_irreps rotated z");
}

int main(void) {
    TEST_SUITE("fb_rotate_irreps basic");
    reset_test_stats();

    test_fb_rotate_irreps_rejects_invalid_args();
    test_fb_rotate_irreps_leaves_scalar_channels_invariant();
    test_fb_rotate_irreps_rotates_the_l1_block_for_each_channel();

    print_test_summary("fb_rotate_irreps basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}