/* Test for cpcon_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cpcon_(char *uplo, int *n, float *ap, int *ipiv, float *anorm, float *rcond, float *work, int *info);

static void test_cpcon_basic(void) {
    TEST_SUITE("cpcon_ basic");

    TEST_CASE("computes the current reciprocal condition estimate");
    {
        char uplo = 'U';
        int n = 2;
        float ap[6] = {2.0F, 0.0F, 0.0F, 0.0F, 4.0F, 0.0F};
        int ipiv[2] = {1, 2};
        float anorm = 8.0F;
        float rcond = 0.0F;
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int info = -1;

        cpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0e-6F, "rcond");
    }

    TEST_CASE("reports invalid inputs and handles zero size or zero norm");
    {
        char uplo = 'X';
        int n = 1;
        float ap[2] = {2.0F, 0.0F};
        int ipiv[1] = {1};
        float anorm = 2.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};
        int info = 0;

        cpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, -1, "invalid uplo info");

        uplo = 'L';
        n = -1;
        info = 0;
        cpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");

        n = 1;
        anorm = -1.0F;
        info = 0;
        cpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, -5, "negative anorm info");

        n = 0;
        anorm = 1.0F;
        rcond = 0.0F;
        info = -1;
        cpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "zero size rcond");

        n = 1;
        anorm = 0.0F;
        rcond = -1.0F;
        cpcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zero anorm rcond");
    }
}

int main(void) {
    srand(42);
    test_cpcon_basic();
    print_test_summary("cpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
