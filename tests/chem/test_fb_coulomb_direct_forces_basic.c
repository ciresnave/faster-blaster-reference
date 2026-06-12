#include "fb_chem.h"
#include "test_common.h"

#include "test_chem_helpers.h"

static void test_fb_coulomb_direct_forces_match_two_charge_force_balance(void) {
    TEST_CASE("fb_coulomb_direct_forces matches the two-charge force law");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, 1.0f};
    const float expected[6] = {-0.25f, 0.0f, 0.0f, 0.25f, 0.0f, 0.0f};
    float forces[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_coulomb_direct_forces(positions, charges, 2, forces);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_coulomb_direct_forces status");
    assert_float_array_close(forces, expected, 6, 1e-6f, "fb_coulomb_direct_forces output");
}

static void test_fb_coulomb_direct_forces_invalid_args(void) {
    TEST_CASE("fb_coulomb_direct_forces rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_coulomb_direct_forces(positions, charges, 2, NULL), (int)FB_STATUS_INVALID_ARG, "fb_coulomb_direct_forces rejects null forces");
}

int main(void) {
    TEST_SUITE("fb_coulomb_direct_forces basic");
    reset_test_stats();

    test_fb_coulomb_direct_forces_match_two_charge_force_balance();
    test_fb_coulomb_direct_forces_invalid_args();

    print_test_summary("fb_coulomb_direct_forces basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}