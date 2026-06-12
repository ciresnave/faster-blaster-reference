#include "fb_chem.h"
#include "test_common.h"

#include "test_chem_helpers.h"

static void test_fb_pme_forces_match_ewald_delegate(void) {
    TEST_CASE("fb_pme_forces matches the reference Ewald path");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };
    const int grid_size[3] = {8, 8, 8};
    float expected[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float actual[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_ewald_forces(positions, charges, 2, cell, 0.5f, 5, expected), (int)FB_STATUS_SUCCESS, "fb_ewald_forces reference status");
    ASSERT_EQ_INT((int)fb_pme_forces(positions, charges, 2, cell, grid_size, 4, 0.5f, actual), (int)FB_STATUS_SUCCESS, "fb_pme_forces status");
    assert_float_array_close(actual, expected, 6, 1e-6f, "fb_pme_forces output");
    ASSERT_EQ_FLT(actual[0] + actual[3], 0.0f, 1e-3f, "fb_pme_forces action-reaction in x");
}

static void test_fb_pme_forces_invalid_args(void) {
    TEST_CASE("fb_pme_forces rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };
    const int grid_size[3] = {8, 8, 8};

    ASSERT_EQ_INT((int)fb_pme_forces(positions, charges, 2, cell, grid_size, 4, 0.5f, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pme_forces rejects null forces");
}

int main(void) {
    TEST_SUITE("fb_pme_forces basic");
    reset_test_stats();

    test_fb_pme_forces_match_ewald_delegate();
    test_fb_pme_forces_invalid_args();

    print_test_summary("fb_pme_forces basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}