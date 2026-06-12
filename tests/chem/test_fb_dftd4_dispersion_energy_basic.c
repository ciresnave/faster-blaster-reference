#include "fb_chem.h"
#include "test_common.h"

static void test_fb_dftd4_dispersion_energy_matches_d3_delegate(void) {
    TEST_CASE("fb_dftd4_dispersion_energy delegates to the D3 reference formula");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};
    const float polarizabilities[2] = {1.2f, 1.2f};
    float d3_energy = 0.0f;
    float d4_energy = 0.0f;

    ASSERT_EQ_INT((int)fb_dftd3_dispersion_energy(positions, atomic_numbers, 2, c6_params, &d3_energy), (int)FB_STATUS_SUCCESS, "fb_dftd3_dispersion_energy setup status");
    ASSERT_EQ_INT((int)fb_dftd4_dispersion_energy(positions, atomic_numbers, 2, c6_params, polarizabilities, &d4_energy), (int)FB_STATUS_SUCCESS, "fb_dftd4_dispersion_energy status");
    ASSERT_EQ_FLT(d4_energy, d3_energy, 1e-6f, "fb_dftd4_dispersion_energy output");
}

static void test_fb_dftd4_dispersion_energy_invalid_args(void) {
    TEST_CASE("fb_dftd4_dispersion_energy rejects invalid arguments");

    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};
    const float polarizabilities[2] = {1.2f, 1.2f};
    float energy = 0.0f;

    ASSERT_EQ_INT((int)fb_dftd4_dispersion_energy(NULL, atomic_numbers, 2, c6_params, polarizabilities, &energy), (int)FB_STATUS_INVALID_ARG, "fb_dftd4_dispersion_energy rejects null positions");
}

int main(void) {
    TEST_SUITE("fb_dftd4_dispersion_energy basic");
    reset_test_stats();

    test_fb_dftd4_dispersion_energy_matches_d3_delegate();
    test_fb_dftd4_dispersion_energy_invalid_args();

    print_test_summary("fb_dftd4_dispersion_energy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}