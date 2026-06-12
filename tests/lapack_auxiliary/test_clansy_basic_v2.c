/* Additional deterministic tests for clansy_. */
#include "../test_common.h"

typedef float _Complex fcomplex;

extern float clansy_(const char *norm, const char *uplo, const int *n, const fcomplex *matrix, const int *lda,
                     float *work);

#define TOL 1e-5F
#define FC(r, i) ((fcomplex)__builtin_complex((float)(r), (float)(i)))

static void test_clansy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("clansy_ v2");

    TEST_CASE("Uses only the upper subset in a non-unit stride layout for the one norm");
    {
        int n = 3;
        int lda = 5;
        float work[5] = {0.0F, 0.0F, 0.0F, 77.0F, 78.0F};
        fcomplex matrix[15] = {
            FC(2.0F, 0.0F), FC(900.0F, 9.0F), FC(901.0F, 9.0F), FC(902.0F, 9.0F), FC(903.0F, 9.0F),
            FC(-1.0F, 0.0F), FC(5.0F, 0.0F), FC(904.0F, 9.0F), FC(905.0F, 9.0F), FC(906.0F, 9.0F),
            FC(3.0F, 0.0F), FC(-2.0F, 0.0F), FC(1.0F, 0.0F), FC(907.0F, 9.0F), FC(908.0F, 9.0F),
        };
        float value = clansy_("1", "U", &n, matrix, &lda, work);

        ASSERT_EQ_FLT(value, 8.0F, TOL, "clansy_ computes the upper subset one norm");
        ASSERT_EQ_FLT(work[0], 6.0F, TOL, "clansy_ accumulates the first subset row sum");
        ASSERT_EQ_FLT(work[1], 8.0F, TOL, "clansy_ accumulates the second subset row sum");
        ASSERT_EQ_FLT(work[2], 6.0F, TOL, "clansy_ accumulates the third subset row sum");
        ASSERT_EQ_FLT(work[3], 77.0F, TOL, "clansy_ leaves trailing subset work entries untouched");
        ASSERT_EQ_FLT(work[4], 78.0F, TOL, "clansy_ leaves the final subset work entry untouched");
    }
}

static void test_clansy_detects_invalid_norm_nonunit_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit stride layout and preserves the work subset buffer");
    {
        int n = 3;
        int lda = 5;
        float work[5] = {11.0F, 12.0F, 13.0F, 77.0F, 78.0F};
        fcomplex matrix[15] = {
            FC(2.0F, 0.0F), FC(900.0F, 9.0F), FC(901.0F, 9.0F), FC(902.0F, 9.0F), FC(903.0F, 9.0F),
            FC(-1.0F, 0.0F), FC(5.0F, 0.0F), FC(904.0F, 9.0F), FC(905.0F, 9.0F), FC(906.0F, 9.0F),
            FC(3.0F, 0.0F), FC(-2.0F, 0.0F), FC(1.0F, 0.0F), FC(907.0F, 9.0F), FC(908.0F, 9.0F),
        };
        float value = clansy_("X", "U", &n, matrix, &lda, work);

        ASSERT_EQ_FLT(value, 0.0F, TOL, "clansy_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 11.0F, TOL, "clansy_ preserves the first invalid subset work entry");
        ASSERT_EQ_FLT(work[1], 12.0F, TOL, "clansy_ preserves the second invalid subset work entry");
        ASSERT_EQ_FLT(work[2], 13.0F, TOL, "clansy_ preserves the third invalid subset work entry");
        ASSERT_EQ_FLT(work[3], 77.0F, TOL, "clansy_ preserves trailing invalid subset work entries");
        ASSERT_EQ_FLT(work[4], 78.0F, TOL, "clansy_ preserves the final invalid subset work entry");
    }
}

int main(void) {
    test_clansy_upper_subset_nonunit_layout();
    test_clansy_detects_invalid_norm_nonunit_layout();
    print_test_summary("clansy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}