#include "fb_chem.h"
#include "test_common.h"

static void test_fb_ewald_energy_uses_cell_diagonal_only(void) {
    TEST_CASE("fb_ewald_energy ignores off-diagonal cell terms in the wrapper");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell_diag[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };
    const float cell_skew[9] = {
        10.0f, 2.0f, 3.0f,
        4.0f, 10.0f, 5.0f,
        6.0f, 7.0f, 10.0f
    };
    float energy_diag = 0.0f;
    float energy_skew = 0.0f;

    ASSERT_EQ_INT((int)fb_ewald_energy(positions, charges, 2, cell_diag, 0.5f, 1, &energy_diag), (int)FB_STATUS_SUCCESS, "fb_ewald_energy diagonal-cell status");
    ASSERT_EQ_INT((int)fb_ewald_energy(positions, charges, 2, cell_skew, 0.5f, 1, &energy_skew), (int)FB_STATUS_SUCCESS, "fb_ewald_energy skew-cell status");
    ASSERT_EQ_FLT(energy_skew, energy_diag, 1e-6f, "fb_ewald_energy output");
}

static void test_fb_ewald_energy_invalid_args(void) {
    TEST_CASE("fb_ewald_energy rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    float energy = 0.0f;

    ASSERT_EQ_INT((int)fb_ewald_energy(positions, charges, 2, NULL, 0.5f, 1, &energy), (int)FB_STATUS_INVALID_ARG, "fb_ewald_energy rejects null cell");
}

int main(void) {
    TEST_SUITE("fb_ewald_energy basic");
    reset_test_stats();

    test_fb_ewald_energy_uses_cell_diagonal_only();
    test_fb_ewald_energy_invalid_args();

    print_test_summary("fb_ewald_energy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}