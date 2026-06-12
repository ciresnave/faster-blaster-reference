#include "fb_chem.h"
#include "test_common.h"

static void test_fb_dftd3_dispersion_energy_matches_reference_formula(void) {
    TEST_CASE("fb_dftd3_dispersion_energy matches the simplified C6 over r^6 formula");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};
    const float expected = -64.0f / 65.0f;
    float energy = 0.0f;

    fb_status_t status = fb_dftd3_dispersion_energy(positions, atomic_numbers, 2, c6_params, &energy);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dftd3_dispersion_energy status");
    ASSERT_EQ_FLT(energy, expected, 1e-6f, "fb_dftd3_dispersion_energy output");
}

static void test_fb_dftd3_dispersion_energy_invalid_args(void) {
    TEST_CASE("fb_dftd3_dispersion_energy rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    float energy = 0.0f;

    ASSERT_EQ_INT((int)fb_dftd3_dispersion_energy(positions, atomic_numbers, 2, NULL, &energy), (int)FB_STATUS_INVALID_ARG, "fb_dftd3_dispersion_energy rejects null C6 parameters");
}

int main(void) {
    TEST_SUITE("fb_dftd3_dispersion_energy basic");
    reset_test_stats();

    test_fb_dftd3_dispersion_energy_matches_reference_formula();
    test_fb_dftd3_dispersion_energy_invalid_args();

    print_test_summary("fb_dftd3_dispersion_energy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}