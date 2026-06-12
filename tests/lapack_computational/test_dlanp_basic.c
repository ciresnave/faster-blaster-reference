/* Test for dlanp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlanp_(const char *norm, const char *uplo, int *n, double *ap, double *work, double *result);

static void test_dlanp_basic(void) {
    TEST_SUITE("dlanp_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        double ap[1] = {7.0};
        double work[2] = {12.0, 13.0};
        double result = -1.0;

        dlanp_(&norm, &uplo, &n, ap, work, &result);

        ASSERT_EQ_DBL(result, 0.0, 0.0, "dlanp_ zero-size norm");
        ASSERT_EQ_DBL(work[0], 12.0, 0.0, "dlanp_ preserves work[0]");
        ASSERT_EQ_DBL(work[1], 13.0, 0.0, "dlanp_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full packed length");
    {
        char norm = 'F';
        char uplo = 'L';
        int n = 3;
        double ap[6] = {1.0, -2.0, 3.0, 4.0, -5.0, 6.0};
        double work[2] = {21.0, 22.0};
        double result = -1.0;

        dlanp_(&norm, &uplo, &n, ap, work, &result);

        ASSERT_EQ_DBL(result, 9.539392014169456, 1.0E-12, "dlanp_ Frobenius norm over packed entries");
        ASSERT_EQ_DBL(work[0], 21.0, 0.0, "dlanp_ Frobenius path preserves work[0]");
        ASSERT_EQ_DBL(work[1], 22.0, 0.0, "dlanp_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute packed entry");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {-1.0, 2.0, -3.0, 4.0, -5.0, 6.0};
        double work[1] = {31.0};
        double result = -1.0;

        dlanp_(&norm, &uplo, &n, ap, work, &result);

        ASSERT_EQ_DBL(result, 6.0, 0.0, "dlanp_ maximum absolute packed entry");
        ASSERT_EQ_DBL(work[0], 31.0, 0.0, "dlanp_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_dlanp_basic();
    print_test_summary("dlanp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
