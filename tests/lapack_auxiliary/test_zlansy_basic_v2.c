/* Additional deterministic tests for zlansy_. */
#include "../test_common.h"

typedef double _Complex dcomplex;

extern double zlansy_(const char *norm, const char *uplo, const int *n, const dcomplex *matrix, const int *lda,
                      double *work);

#define TOL 1e-12
#define ZC(r, i) ((dcomplex)__builtin_complex((double)(r), (double)(i)))

static void test_zlansy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlansy_ v2");

    TEST_CASE("Uses only the upper subset in a non-unit stride layout for the one norm");
    {
        int n = 3;
        int lda = 5;
        double work[5] = {0.0, 0.0, 0.0, 77.0, 78.0};
        dcomplex matrix[15] = {
            ZC(2.0, 0.0), ZC(900.0, 9.0), ZC(901.0, 9.0), ZC(902.0, 9.0), ZC(903.0, 9.0),
            ZC(-1.0, 0.0), ZC(5.0, 0.0), ZC(904.0, 9.0), ZC(905.0, 9.0), ZC(906.0, 9.0),
            ZC(3.0, 0.0), ZC(-2.0, 0.0), ZC(1.0, 0.0), ZC(907.0, 9.0), ZC(908.0, 9.0),
        };
        double value = zlansy_("1", "U", &n, matrix, &lda, work);

        ASSERT_EQ_DBL(value, 8.0, TOL, "zlansy_ computes the upper subset one norm");
        ASSERT_EQ_DBL(work[0], 6.0, TOL, "zlansy_ accumulates the first subset row sum");
        ASSERT_EQ_DBL(work[1], 8.0, TOL, "zlansy_ accumulates the second subset row sum");
        ASSERT_EQ_DBL(work[2], 6.0, TOL, "zlansy_ accumulates the third subset row sum");
        ASSERT_EQ_DBL(work[3], 77.0, TOL, "zlansy_ leaves trailing subset work entries untouched");
        ASSERT_EQ_DBL(work[4], 78.0, TOL, "zlansy_ leaves the final subset work entry untouched");
    }
}

static void test_zlansy_detects_invalid_norm_nonunit_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit stride layout and preserves the work subset buffer");
    {
        int n = 3;
        int lda = 5;
        double work[5] = {11.0, 12.0, 13.0, 77.0, 78.0};
        dcomplex matrix[15] = {
            ZC(2.0, 0.0), ZC(900.0, 9.0), ZC(901.0, 9.0), ZC(902.0, 9.0), ZC(903.0, 9.0),
            ZC(-1.0, 0.0), ZC(5.0, 0.0), ZC(904.0, 9.0), ZC(905.0, 9.0), ZC(906.0, 9.0),
            ZC(3.0, 0.0), ZC(-2.0, 0.0), ZC(1.0, 0.0), ZC(907.0, 9.0), ZC(908.0, 9.0),
        };
        double value = zlansy_("X", "U", &n, matrix, &lda, work);

        ASSERT_EQ_DBL(value, 0.0, TOL, "zlansy_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 11.0, TOL, "zlansy_ preserves the first invalid subset work entry");
        ASSERT_EQ_DBL(work[1], 12.0, TOL, "zlansy_ preserves the second invalid subset work entry");
        ASSERT_EQ_DBL(work[2], 13.0, TOL, "zlansy_ preserves the third invalid subset work entry");
        ASSERT_EQ_DBL(work[3], 77.0, TOL, "zlansy_ preserves trailing invalid subset work entries");
        ASSERT_EQ_DBL(work[4], 78.0, TOL, "zlansy_ preserves the final invalid subset work entry");
    }
}

int main(void) {
    test_zlansy_upper_subset_nonunit_layout();
    test_zlansy_detects_invalid_norm_nonunit_layout();
    print_test_summary("zlansy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}