#include "fb_chem.h"
#include "test_common.h"

#include "test_chem_helpers.h"

static void test_fb_ewald_forces_use_cell_diagonal_only(void) {
    TEST_CASE("fb_ewald_forces ignores off-diagonal cell terms in the wrapper");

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
    float forces_diag[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float forces_skew[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_ewald_forces(positions, charges, 2, cell_diag, 0.5f, 1, forces_diag), (int)FB_STATUS_SUCCESS, "fb_ewald_forces diagonal-cell status");
    ASSERT_EQ_INT((int)fb_ewald_forces(positions, charges, 2, cell_skew, 0.5f, 1, forces_skew), (int)FB_STATUS_SUCCESS, "fb_ewald_forces skew-cell status");
    assert_float_array_close(forces_skew, forces_diag, 6, 1e-6f, "fb_ewald_forces output");
    ASSERT_EQ_FLT(forces_diag[0] + forces_diag[3], 0.0f, 1e-3f, "fb_ewald_forces action-reaction in x");
}

static void test_fb_ewald_forces_invalid_args(void) {
    TEST_CASE("fb_ewald_forces rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell_diag[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };

    ASSERT_EQ_INT((int)fb_ewald_forces(positions, charges, 2, cell_diag, 0.5f, 1, NULL), (int)FB_STATUS_INVALID_ARG, "fb_ewald_forces rejects null forces");
}

int main(void) {
    TEST_SUITE("fb_ewald_forces basic");
    reset_test_stats();

    test_fb_ewald_forces_use_cell_diagonal_only();
    test_fb_ewald_forces_invalid_args();

    print_test_summary("fb_ewald_forces basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}