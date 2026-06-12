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

static void test_fb_neighbor_list_celllist_invalid_args(void) {
    TEST_SUITE("fb_neighbor_list_celllist basic");
    TEST_CASE("fb_neighbor_list_celllist rejects the same invalid arguments as allpairs");

    {
        float positions[3] = {0.0f, 0.0f, 0.0f};
        float cell[3] = {1.0f, 1.0f, 1.0f};
        int neighbors[2] = {0, 0};
        int num_pairs = 0;
        fb_status_t status = fb_neighbor_list_celllist(NULL, 1, 1.0f, cell, neighbors, &num_pairs, 1);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "celllist null positions");
        status = fb_neighbor_list_celllist(positions, 1, 0.0f, cell, neighbors, &num_pairs, 1);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "celllist nonpositive cutoff");
    }
}

static void test_fb_neighbor_list_celllist_matches_allpairs_and_ignores_cell(void) {
    TEST_CASE("fb_neighbor_list_celllist matches allpairs and ignores the cell parameter");

    {
        float positions[12] = {
            0.0f, 0.0f, 0.0f,
            1.0f, 0.0f, 0.0f,
            2.0f, 0.0f, 0.0f,
            4.0f, 0.0f, 0.0f,
        };
        float cell[9] = {99.0f, -1.0f, 3.0f, 7.0f, 8.0f, 9.0f, 5.0f, 4.0f, 2.0f};
        int direct_neighbors[12] = {0};
        int wrapper_neighbors[12] = {0};
        int direct_pairs = 0;
        int wrapper_pairs = 0;
        fb_status_t direct_status = fb_neighbor_list_allpairs(positions, 4, 1.1f,
                                                              direct_neighbors, &direct_pairs, 6);
        fb_status_t wrapper_status = fb_neighbor_list_celllist(positions, 4, 1.1f, cell,
                                                               wrapper_neighbors, &wrapper_pairs, 6);

        ASSERT_EQ_INT((int)wrapper_status, (int)direct_status, "celllist status");
        ASSERT_EQ_INT(wrapper_pairs, direct_pairs, "celllist pair count");
        assert_int_array_eq(wrapper_neighbors, direct_neighbors, direct_pairs * 2, "celllist pairs");

        wrapper_pairs = -1;
        wrapper_status = fb_neighbor_list_celllist(positions, 4, 1.1f, NULL,
                                                   wrapper_neighbors, &wrapper_pairs, 6);
        ASSERT_EQ_INT((int)wrapper_status, (int)direct_status, "celllist null cell status");
        ASSERT_EQ_INT(wrapper_pairs, direct_pairs, "celllist null cell pair count");
        assert_int_array_eq(wrapper_neighbors, direct_neighbors, direct_pairs * 2, "celllist null cell pairs");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_neighbor_list_celllist_invalid_args();
    test_fb_neighbor_list_celllist_matches_allpairs_and_ignores_cell();
    print_test_summary("fb_neighbor_list_celllist");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}