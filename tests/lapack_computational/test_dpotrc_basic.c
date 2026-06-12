/* Test for dpotrc_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dpotrc_basic(void) {
    TEST_SUITE("dpotrc_ basic");

    TEST_CASE("n=0 quick return preserves rcond");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        double a[1] = {7.0};
        double work[1] = {9.0};
        double rcond = 5.0;

        dpotrc_(&uplo, &n, a, &lda, work, &rcond, &info);

        ASSERT_EQ_INT(0, info, "dpotrc_ quick return succeeds");
        ASSERT_EQ_DBL(rcond, 5.0, 0.0, "dpotrc_ quick return preserves rcond");
    }

    TEST_CASE("uses the ratio of smallest to largest diagonal magnitudes");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int info = -1;
        double a[9] = {-4.0, 0.0, 0.0, 7.0, -2.0, 0.0, 8.0, 9.0, -1.0};
        double work[1] = {0.0};
        double rcond = -1.0;

        dpotrc_(&uplo, &n, a, &lda, work, &rcond, &info);

        ASSERT_EQ_INT(0, info, "dpotrc_ ratio case succeeds");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0E-12, "dpotrc_ reports min(abs(diag))/max(abs(diag))");
    }

    TEST_CASE("returns zero when any diagonal magnitude is zero");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        double a[4] = {3.0, 0.0, 1.0, 0.0};
        double work[1] = {0.0};
        double rcond = -1.0;

        dpotrc_(&uplo, &n, a, &lda, work, &rcond, &info);

        ASSERT_EQ_INT(0, info, "dpotrc_ zero-diagonal case succeeds");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dpotrc_ reports zero reciprocal condition estimate");
    }
}

int main(void) {
    srand(42);
    test_dpotrc_basic();
    print_test_summary("dpotrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
