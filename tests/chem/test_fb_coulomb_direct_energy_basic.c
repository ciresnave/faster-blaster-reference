#include "fb_chem.h"
#include "test_common.h"

static void test_fb_coulomb_direct_energy_matches_two_charge_formula(void) {
    TEST_CASE("fb_coulomb_direct_energy matches the two-charge Coulomb formula");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, 1.0f};
    float energy = 0.0f;

    fb_status_t status = fb_coulomb_direct_energy(positions, charges, 2, &energy);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_coulomb_direct_energy status");
    ASSERT_EQ_FLT(energy, 0.5f, 1e-6f, "fb_coulomb_direct_energy output");
}

static void test_fb_coulomb_direct_energy_invalid_args(void) {
    TEST_CASE("fb_coulomb_direct_energy rejects invalid arguments");

    const float charges[2] = {1.0f, 1.0f};
    float energy = 0.0f;

    ASSERT_EQ_INT((int)fb_coulomb_direct_energy(NULL, charges, 2, &energy), (int)FB_STATUS_INVALID_ARG, "fb_coulomb_direct_energy rejects null positions");
}

int main(void) {
    TEST_SUITE("fb_coulomb_direct_energy basic");
    reset_test_stats();

    test_fb_coulomb_direct_energy_matches_two_charge_formula();
    test_fb_coulomb_direct_energy_invalid_args();

    print_test_summary("fb_coulomb_direct_energy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}