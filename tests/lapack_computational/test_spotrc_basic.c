/* Test for spotrc_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_spotrc_basic(void) {
    TEST_SUITE("spotrc_ basic");

    TEST_CASE("n=0 quick return preserves rcond");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        float a[1] = {7.0F};
        float work[1] = {9.0F};
        float rcond = 5.0F;

        spotrc_(&uplo, &n, a, &lda, work, &rcond, &info);

        ASSERT_EQ_INT(0, info, "spotrc_ quick return succeeds");
        ASSERT_EQ_FLT(rcond, 5.0F, 0.0F, "spotrc_ quick return preserves rcond");
    }

    TEST_CASE("uses the ratio of smallest to largest diagonal magnitudes");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int info = -1;
        float a[9] = {-4.0F, 0.0F, 0.0F, 7.0F, -2.0F, 0.0F, 8.0F, 9.0F, -1.0F};
        float work[1] = {0.0F};
        float rcond = -1.0F;

        spotrc_(&uplo, &n, a, &lda, work, &rcond, &info);

        ASSERT_EQ_INT(0, info, "spotrc_ ratio case succeeds");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0E-6F, "spotrc_ reports min(abs(diag))/max(abs(diag))");
    }

    TEST_CASE("returns zero when any diagonal magnitude is zero");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        float a[4] = {3.0F, 0.0F, 1.0F, 0.0F};
        float work[1] = {0.0F};
        float rcond = -1.0F;

        spotrc_(&uplo, &n, a, &lda, work, &rcond, &info);

        ASSERT_EQ_INT(0, info, "spotrc_ zero-diagonal case succeeds");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "spotrc_ reports zero reciprocal condition estimate");
    }
}

int main(void) {
    srand(42);
    test_spotrc_basic();
    print_test_summary("spotrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
