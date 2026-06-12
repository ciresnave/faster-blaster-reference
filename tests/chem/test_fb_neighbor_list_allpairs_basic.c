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

static void test_fb_neighbor_list_allpairs_invalid_args(void) {
    TEST_SUITE("fb_neighbor_list_allpairs basic");
    TEST_CASE("fb_neighbor_list_allpairs rejects invalid arguments");

    {
        float positions[3] = {0.0f, 0.0f, 0.0f};
        int neighbors[2] = {0, 0};
        int num_pairs = 0;
        fb_status_t status = fb_neighbor_list_allpairs(NULL, 1, 1.0f, neighbors, &num_pairs, 1);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "allpairs null positions");
        status = fb_neighbor_list_allpairs(positions, 0, 1.0f, neighbors, &num_pairs, 1);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "allpairs zero atoms");
        status = fb_neighbor_list_allpairs(positions, 1, 0.0f, neighbors, &num_pairs, 1);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "allpairs nonpositive cutoff");
    }
}

static void test_fb_neighbor_list_allpairs_large_cutoff_returns_all_pairs(void) {
    TEST_CASE("fb_neighbor_list_allpairs returns all pairs for a large cutoff");

    {
        float positions[9] = {
            0.0f, 0.0f, 0.0f,
            1.0f, 0.0f, 0.0f,
            2.0f, 0.0f, 0.0f,
        };
        int neighbors[6] = {0};
        int num_pairs = 0;
        const int expected_pairs[6] = {0, 1, 0, 2, 1, 2};
        fb_status_t status = fb_neighbor_list_allpairs(positions, 3, 10.0f, neighbors, &num_pairs, 3);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "allpairs large cutoff status");
        ASSERT_EQ_INT(num_pairs, 3, "allpairs large cutoff pair count");
        assert_int_array_eq(neighbors, expected_pairs, 6, "allpairs large cutoff pairs");
    }
}

static void test_fb_neighbor_list_allpairs_small_cutoff_filters_distant_pairs(void) {
    TEST_CASE("fb_neighbor_list_allpairs filters distant pairs with a small cutoff");

    {
        float positions[9] = {
            0.0f, 0.0f, 0.0f,
            1.0f, 0.0f, 0.0f,
            2.0f, 0.0f, 0.0f,
        };
        int neighbors[6] = {0};
        int num_pairs = 0;
        const int expected_pairs[4] = {0, 1, 1, 2};
        fb_status_t status = fb_neighbor_list_allpairs(positions, 3, 1.1f, neighbors, &num_pairs, 3);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "allpairs small cutoff status");
        ASSERT_EQ_INT(num_pairs, 2, "allpairs small cutoff pair count");
        assert_int_array_eq(neighbors, expected_pairs, 4, "allpairs small cutoff pairs");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_neighbor_list_allpairs_invalid_args();
    test_fb_neighbor_list_allpairs_large_cutoff_returns_all_pairs();
    test_fb_neighbor_list_allpairs_small_cutoff_filters_distant_pairs();
    print_test_summary("fb_neighbor_list_allpairs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}