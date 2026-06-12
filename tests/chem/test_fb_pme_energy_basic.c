#include "fb_chem.h"
#include "test_common.h"

static void test_fb_pme_energy_matches_ewald_delegate(void) {
    TEST_CASE("fb_pme_energy matches the reference Ewald path");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };
    const int grid_size[3] = {8, 8, 8};
    float expected = 0.0f;
    float actual = 0.0f;

    ASSERT_EQ_INT((int)fb_ewald_energy(positions, charges, 2, cell, 0.5f, 5, &expected), (int)FB_STATUS_SUCCESS, "fb_ewald_energy reference status");
    ASSERT_EQ_INT((int)fb_pme_energy(positions, charges, 2, cell, grid_size, 4, 0.5f, &actual), (int)FB_STATUS_SUCCESS, "fb_pme_energy status");
    ASSERT_EQ_FLT(actual, expected, 1e-6f, "fb_pme_energy output");
}

static void test_fb_pme_energy_invalid_args(void) {
    TEST_CASE("fb_pme_energy rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const int grid_size[3] = {8, 8, 8};
    float energy = 0.0f;

    ASSERT_EQ_INT((int)fb_pme_energy(positions, charges, 2, NULL, grid_size, 4, 0.5f, &energy), (int)FB_STATUS_INVALID_ARG, "fb_pme_energy rejects null cell");
}

int main(void) {
    TEST_SUITE("fb_pme_energy basic");
    reset_test_stats();

    test_fb_pme_energy_matches_ewald_delegate();
    test_fb_pme_energy_invalid_args();

    print_test_summary("fb_pme_energy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}