/* Test for dlangs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlangs_(const char *norm, int *m, int *n, double *a, int *lda, double *work, double *result);

static void test_dlangs_basic(void) {
    TEST_SUITE("dlangs_ basic");

    TEST_CASE("zero-size matrix returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        int m = 0;
        int n = 2;
        int lda = 3;
        double a[3] = {1.0, -2.0, 7.0};
        double work[2] = {12.0, 13.0};
        double result = -1.0;

        dlangs_(&norm, &m, &n, a, &lda, work, &result);

        ASSERT_EQ_DBL(result, 0.0, 0.0, "dlangs_ zero-size norm");
        ASSERT_EQ_DBL(work[0], 12.0, 0.0, "dlangs_ preserves work[0]");
        ASSERT_EQ_DBL(work[1], 13.0, 0.0, "dlangs_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the active rectangular block");
    {
        char norm = 'F';
        int m = 2;
        int n = 3;
        int lda = 3;
        double a[9] = {1.0, -2.0, 91.0, 3.0, 4.0, 92.0, -5.0, 6.0, 93.0};
        double work[2] = {21.0, 22.0};
        double result = -1.0;

        dlangs_(&norm, &m, &n, a, &lda, work, &result);

        ASSERT_EQ_DBL(result, 9.539392014169456, 1.0E-12, "dlangs_ Frobenius norm over active entries");
        ASSERT_EQ_DBL(work[0], 21.0, 0.0, "dlangs_ Frobenius path preserves work[0]");
        ASSERT_EQ_DBL(work[1], 22.0, 0.0, "dlangs_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute active entry");
    {
        char norm = 'M';
        int m = 2;
        int n = 3;
        int lda = 3;
        double a[9] = {-1.0, 2.0, 51.0, 3.0, -4.0, 52.0, -5.0, 6.0, 53.0};
        double work[1] = {31.0};
        double result = -1.0;

        dlangs_(&norm, &m, &n, a, &lda, work, &result);

        ASSERT_EQ_DBL(result, 6.0, 0.0, "dlangs_ maximum absolute active entry");
        ASSERT_EQ_DBL(work[0], 31.0, 0.0, "dlangs_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_dlangs_basic();
    print_test_summary("dlangs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
