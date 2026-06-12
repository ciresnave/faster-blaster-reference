/* Additional deterministic tests for dlansy_. */
#include "../test_common.h"

extern double dlansy_(const char *norm, const char *uplo, const int *n, const double *matrix, const int *lda,
                      double *work);

#define TOL 1e-12

static void test_dlansy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("dlansy_ v2");

    TEST_CASE("Uses only the upper subset in a non-unit stride layout for the one norm");
    {
        int n = 3;
        int lda = 5;
        double work[5] = {0.0, 0.0, 0.0, 77.0, 78.0};
        double matrix[15] = {
            2.0, 900.0, 901.0, 902.0, 903.0,
            -1.0, 5.0, 904.0, 905.0, 906.0,
            3.0, -2.0, 1.0, 907.0, 908.0,
        };
        double value = dlansy_("1", "U", &n, matrix, &lda, work);

        ASSERT_EQ_DBL(value, 8.0, TOL, "dlansy_ computes the upper subset one norm");
        ASSERT_EQ_DBL(work[0], 6.0, TOL, "dlansy_ accumulates the first subset row sum");
        ASSERT_EQ_DBL(work[1], 8.0, TOL, "dlansy_ accumulates the second subset row sum");
        ASSERT_EQ_DBL(work[2], 6.0, TOL, "dlansy_ accumulates the third subset row sum");
        ASSERT_EQ_DBL(work[3], 77.0, TOL, "dlansy_ leaves trailing subset work entries untouched");
        ASSERT_EQ_DBL(work[4], 78.0, TOL, "dlansy_ leaves the final subset work entry untouched");
    }
}

static void test_dlansy_detects_invalid_norm_nonunit_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit stride layout and preserves the work subset buffer");
    {
        int n = 3;
        int lda = 5;
        double work[5] = {11.0, 12.0, 13.0, 77.0, 78.0};
        double matrix[15] = {
            2.0, 900.0, 901.0, 902.0, 903.0,
            -1.0, 5.0, 904.0, 905.0, 906.0,
            3.0, -2.0, 1.0, 907.0, 908.0,
        };
        double value = dlansy_("X", "U", &n, matrix, &lda, work);

        ASSERT_EQ_DBL(value, 0.0, TOL, "dlansy_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 11.0, TOL, "dlansy_ preserves the first invalid subset work entry");
        ASSERT_EQ_DBL(work[1], 12.0, TOL, "dlansy_ preserves the second invalid subset work entry");
        ASSERT_EQ_DBL(work[2], 13.0, TOL, "dlansy_ preserves the third invalid subset work entry");
        ASSERT_EQ_DBL(work[3], 77.0, TOL, "dlansy_ preserves trailing invalid subset work entries");
        ASSERT_EQ_DBL(work[4], 78.0, TOL, "dlansy_ preserves the final invalid subset work entry");
    }
}

int main(void) {
    test_dlansy_upper_subset_nonunit_layout();
    test_dlansy_detects_invalid_norm_nonunit_layout();
    print_test_summary("dlansy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}