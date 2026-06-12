#include "fb_chem.h"
#include "test_common.h"

#include "test_chem_helpers.h"

static void test_fb_dftd4_dispersion_forces_match_d3_delegate(void) {
    TEST_CASE("fb_dftd4_dispersion_forces delegates to the D3 reference forces");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};
    const float polarizabilities[2] = {1.2f, 1.2f};
    float d3_forces[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float d4_forces[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_dftd3_dispersion_forces(positions, atomic_numbers, 2, c6_params, d3_forces), (int)FB_STATUS_SUCCESS, "fb_dftd3_dispersion_forces setup status");
    ASSERT_EQ_INT((int)fb_dftd4_dispersion_forces(positions, atomic_numbers, 2, c6_params, polarizabilities, d4_forces), (int)FB_STATUS_SUCCESS, "fb_dftd4_dispersion_forces status");
    assert_float_array_close(d4_forces, d3_forces, 6, 1e-6f, "fb_dftd4_dispersion_forces output");
}

static void test_fb_dftd4_dispersion_forces_invalid_args(void) {
    TEST_CASE("fb_dftd4_dispersion_forces rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};
    const float polarizabilities[2] = {1.2f, 1.2f};

    ASSERT_EQ_INT((int)fb_dftd4_dispersion_forces(positions, atomic_numbers, 2, c6_params, polarizabilities, NULL), (int)FB_STATUS_INVALID_ARG, "fb_dftd4_dispersion_forces rejects null forces");
}

int main(void) {
    TEST_SUITE("fb_dftd4_dispersion_forces basic");
    reset_test_stats();

    test_fb_dftd4_dispersion_forces_match_d3_delegate();
    test_fb_dftd4_dispersion_forces_invalid_args();

    print_test_summary("fb_dftd4_dispersion_forces basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}