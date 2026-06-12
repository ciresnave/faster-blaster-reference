/* Test for dlant_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlant_(const char *norm, const char *uplo, const char *diag, int *n, double *a, int *lda, double *work, double *result);

static void test_dlant_basic(void) {
    TEST_SUITE("dlant_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'U';
        int n = 0;
        int lda = 3;
        double a[3] = {1.0, -2.0, 7.0};
        double work[2] = {12.0, 13.0};
        double result = -1.0;

        dlant_(&norm, &uplo, &diag, &n, a, &lda, work, &result);

        ASSERT_EQ_DBL(result, 0.0, 0.0, "dlant_ zero-size norm");
        ASSERT_EQ_DBL(work[0], 12.0, 0.0, "dlant_ preserves work[0]");
        ASSERT_EQ_DBL(work[1], 13.0, 0.0, "dlant_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full stored square block");
    {
        char norm = 'F';
        char uplo = 'L';
        char diag = 'N';
        int n = 2;
        int lda = 3;
        double a[6] = {1.0, -2.0, 91.0, 3.0, 4.0, 92.0};
        double work[2] = {21.0, 22.0};
        double result = -1.0;

        dlant_(&norm, &uplo, &diag, &n, a, &lda, work, &result);

        ASSERT_EQ_DBL(result, 5.477225575051661, 1.0E-12, "dlant_ Frobenius norm over active square entries");
        ASSERT_EQ_DBL(work[0], 21.0, 0.0, "dlant_ Frobenius path preserves work[0]");
        ASSERT_EQ_DBL(work[1], 22.0, 0.0, "dlant_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute active entry");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'U';
        int n = 2;
        int lda = 3;
        double a[6] = {-1.0, 2.0, 51.0, 3.0, -4.0, 52.0};
        double work[1] = {31.0};
        double result = -1.0;

        dlant_(&norm, &uplo, &diag, &n, a, &lda, work, &result);

        ASSERT_EQ_DBL(result, 4.0, 0.0, "dlant_ maximum absolute active entry");
        ASSERT_EQ_DBL(work[0], 31.0, 0.0, "dlant_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_dlant_basic();
    print_test_summary("dlant_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
