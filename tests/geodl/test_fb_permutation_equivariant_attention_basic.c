#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_permutation_equivariant_attention_single_atom_passthrough(void) {
    TEST_CASE("fb_permutation_equivariant_attention reduces to the value tensor for a single atom");

    const float query[2] = {2.0f, -1.0f};
    const float key[2] = {3.0f, 4.0f};
    const float value[2] = {5.0f, 6.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_permutation_equivariant_attention(query, key, value, 1, 2, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_permutation_equivariant_attention status");
    ASSERT_EQ_FLT(output[0], 5.0f, 1e-6f, "fb_permutation_equivariant_attention output[0]");
    ASSERT_EQ_FLT(output[1], 6.0f, 1e-6f, "fb_permutation_equivariant_attention output[1]");
}

static void test_fb_permutation_equivariant_attention_invalid_args(void) {
    TEST_CASE("fb_permutation_equivariant_attention rejects invalid arguments");

    const float query[1] = {1.0f};
    const float key[1] = {1.0f};
    const float value[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_permutation_equivariant_attention(query, key, value, 1, 0, output), (int)FB_STATUS_INVALID_ARG, "fb_permutation_equivariant_attention rejects non-positive dimension");
}

int main(void) {
    TEST_SUITE("fb_permutation_equivariant_attention basic");
    reset_test_stats();

    test_fb_permutation_equivariant_attention_single_atom_passthrough();
    test_fb_permutation_equivariant_attention_invalid_args();

    print_test_summary("fb_permutation_equivariant_attention basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}