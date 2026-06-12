#include "fb_chem.h"
#include "test_common.h"

#include <stdio.h>

static void assert_int_array_eq(const int *actual, const int *expected, int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_INT(actual[index], expected[index], label);
    }
}

static void test_fb_neighbor_list_verlet_invalid_args(void) {
    TEST_SUITE("fb_neighbor_list_verlet basic");
    TEST_CASE("fb_neighbor_list_verlet rejects invalid arguments propagated to allpairs");

    {
        float positions[3] = {0.0f, 0.0f, 0.0f};
        int neighbors[2] = {0, 0};
        int num_pairs = 0;
        fb_status_t status = fb_neighbor_list_verlet(NULL, 1, 1.0f, 0.5f, neighbors, &num_pairs, 1);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "verlet null positions");
        status = fb_neighbor_list_verlet(positions, 1, 1.0f, -1.0f, neighbors, &num_pairs, 1);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "verlet nonpositive effective cutoff");
    }
}

static void test_fb_neighbor_list_verlet_matches_allpairs_with_skin_expansion(void) {
    TEST_CASE("fb_neighbor_list_verlet matches allpairs with cutoff plus skin");

    {
        float positions[9] = {
            0.0f, 0.0f, 0.0f,
            1.5f, 0.0f, 0.0f,
            3.5f, 0.0f, 0.0f,
        };
        int direct_neighbors[6] = {0};
        int wrapper_neighbors[6] = {0};
        int direct_pairs = 0;
        int wrapper_pairs = 0;
        fb_status_t direct_status = fb_neighbor_list_allpairs(positions, 3, 1.6f,
                                                              direct_neighbors, &direct_pairs, 3);
        fb_status_t wrapper_status = fb_neighbor_list_verlet(positions, 3, 1.1f, 0.5f,
                                                             wrapper_neighbors, &wrapper_pairs, 3);

        ASSERT_EQ_INT((int)wrapper_status, (int)direct_status, "verlet status");
        ASSERT_EQ_INT(wrapper_pairs, direct_pairs, "verlet pair count");
        assert_int_array_eq(wrapper_neighbors, direct_neighbors, direct_pairs * 2, "verlet pairs");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_neighbor_list_verlet_invalid_args();
    test_fb_neighbor_list_verlet_matches_allpairs_with_skin_expansion();
    print_test_summary("fb_neighbor_list_verlet");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}