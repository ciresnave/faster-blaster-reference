/* Test for dlanb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlanb_(const char *norm, int *n, int *k, double *ab, int *ldab, double *work, double *result);

static void test_dlanb_basic(void) {
    TEST_SUITE("dlanb_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        int n = 0;
        int k = 5;
        int ldab = 3;
        double ab[3] = {1.0, -2.0, 7.0};
        double work[2] = {12.0, 13.0};
        double result = -1.0;

        dlanb_(&norm, &n, &k, ab, &ldab, work, &result);

        ASSERT_EQ_DBL(result, 0.0, 0.0, "dlanb_ zero-size norm");
        ASSERT_EQ_DBL(work[0], 12.0, 0.0, "dlanb_ preserves work[0]");
        ASSERT_EQ_DBL(work[1], 13.0, 0.0, "dlanb_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full stored rectangle");
    {
        char norm = 'F';
        int n = 2;
        int k = 0;
        int ldab = 3;
        double ab[6] = {1.0, -2.0, 9.0, 3.0, 4.0, -5.0};
        double work[2] = {21.0, 22.0};
        double result = -1.0;

        dlanb_(&norm, &n, &k, ab, &ldab, work, &result);

        ASSERT_EQ_DBL(result, 11.661903789690601, 1.0E-12, "dlanb_ Frobenius norm over all stored entries");
        ASSERT_EQ_DBL(work[0], 21.0, 0.0, "dlanb_ Frobenius path preserves work[0]");
        ASSERT_EQ_DBL(work[1], 22.0, 0.0, "dlanb_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute stored entry");
    {
        char norm = 'M';
        int n = 2;
        int k = 1;
        int ldab = 3;
        double ab[6] = {-1.0, 2.0, -9.0, 3.0, -4.0, 5.0};
        double work[1] = {31.0};
        double result = -1.0;

        dlanb_(&norm, &n, &k, ab, &ldab, work, &result);

        ASSERT_EQ_DBL(result, 9.0, 0.0, "dlanb_ maximum absolute entry");
        ASSERT_EQ_DBL(work[0], 31.0, 0.0, "dlanb_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_dlanb_basic();
    print_test_summary("dlanb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
