/* Deterministic tests for zbcon_. */
#include "../test_common.h"

extern void zbcon_(char *norm, int *n, float *ab, int *ldab, float *anorm, float *rcond, float *work, float *rwork, int *info);

static void test_zbcon_basic(void) {
    TEST_SUITE("zbcon_ basic");

    TEST_CASE("null matrix or norm pointer reports info minus one");
    {
        char norm = '1';
        int n = 2;
        int ldab = 1;
        float anorm = 3.0F;
        float rcond = 7.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = 99;

        zbcon_(&norm, &n, NULL, &ldab, &anorm, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(info, -1, "zbcon_ rejects null ab");
        ASSERT_EQ_FLT(rcond, 7.0F, 0.0F, "zbcon_ leaves rcond unchanged on null ab");

        info = 99;
        rcond = 8.0F;
        {
            float ab[2] = {1.0F, 0.0F};
            zbcon_(&norm, &n, ab, &ldab, NULL, &rcond, work, rwork, &info);
        }
        ASSERT_EQ_INT(info, -1, "zbcon_ rejects null anorm");
        ASSERT_EQ_FLT(rcond, 8.0F, 0.0F, "zbcon_ leaves rcond unchanged on null anorm");
    }

    TEST_CASE("negative size reports info minus two");
    {
        char norm = 'I';
        int n = -1;
        float ab[2] = {1.0F, 0.0F};
        int ldab = 1;
        float anorm = 2.0F;
        float rcond = 9.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = 99;

        zbcon_(&norm, &n, ab, &ldab, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(info, -2, "zbcon_ reports invalid n");
        ASSERT_EQ_FLT(rcond, 9.0F, 0.0F, "zbcon_ leaves rcond unchanged on invalid n");
    }

    TEST_CASE("zero size returns unit reciprocal condition number");
    {
        char norm = '1';
        int n = 0;
        float ab[1] = {0.0F};
        int ldab = 1;
        float anorm = 2.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = 99;

        zbcon_(&norm, &n, ab, &ldab, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zbcon_ leaves info zero on quick return");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "zbcon_ returns unit rcond for empty matrix");
    }

    TEST_CASE("non-positive anorm returns zero reciprocal condition number");
    {
        char norm = '1';
        int n = 2;
        float ab[4] = {2.0F, 0.0F, 4.0F, 0.0F};
        int ldab = 1;
        float anorm = 0.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = 99;

        zbcon_(&norm, &n, ab, &ldab, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zbcon_ leaves info zero for non-positive anorm");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "zbcon_ returns zero rcond for non-positive anorm");
    }

    TEST_CASE("estimates reciprocal condition number from diagonal magnitudes");
    {
        char norm = '1';
        int n = 2;
        float ab[4] = {2.0F, 0.0F, 4.0F, 0.0F};
        int ldab = 1;
        float anorm = 10.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        float rwork[1] = {0.0F};
        int info = 99;

        zbcon_(&norm, &n, ab, &ldab, &anorm, &rcond, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zbcon_ succeeds for valid inputs");
        ASSERT_EQ_FLT(rcond, 1.0F / 7.5F, 1.0e-6F, "zbcon_ uses reciprocal diagonal magnitudes");
    }
}

int main(void) {
    srand(42);
    test_zbcon_basic();
    print_test_summary("zbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
