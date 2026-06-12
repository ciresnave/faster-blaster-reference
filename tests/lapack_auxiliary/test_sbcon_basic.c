/* Deterministic tests for sbcon_. */
#include "../test_common.h"

extern void sbcon_(char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *anorm, float *rcond, float *work, int *info);

static void test_sbcon_basic(void) {
    TEST_SUITE("sbcon_ basic");

    TEST_CASE("reports invalid n");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = -1;
        int kd = 0;
        float ab[1] = {0.0F};
        int ldab = 1;
        float anorm = 1.0F;
        float rcond = 7.0F;
        float work[1] = {0.0F};
        int info = 99;

        sbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, -4, "sbcon_ reports invalid n");
        ASSERT_EQ_FLT(rcond, 7.0F, 0.0F, "sbcon_ leaves rcond unchanged on invalid n");
    }

    TEST_CASE("reports short ldab");
    {
        char uplo = 'L';
        char diag = 'U';
        int n = 3;
        int kd = 2;
        float ab[2] = {0.0F, 0.0F};
        int ldab = 2;
        float anorm = 1.0F;
        float rcond = 8.0F;
        float work[1] = {0.0F};
        int info = 99;

        sbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, -6, "sbcon_ reports short ldab");
        ASSERT_EQ_FLT(rcond, 8.0F, 0.0F, "sbcon_ leaves rcond unchanged on short ldab");
    }

    TEST_CASE("reports negative anorm");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int kd = 1;
        float ab[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldab = 2;
        float anorm = -1.0F;
        float rcond = 9.0F;
        float work[1] = {0.0F};
        int info = 99;

        sbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, -7, "sbcon_ reports negative anorm");
        ASSERT_EQ_FLT(rcond, 9.0F, 0.0F, "sbcon_ leaves rcond unchanged on negative anorm");
    }

    TEST_CASE("successful inputs return rcond one and info zero");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 0;
        int kd = 0;
        float ab[1] = {0.0F};
        int ldab = 1;
        float anorm = 2.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};
        int info = -1;

        sbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, 0, "sbcon_ clears info on success");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "sbcon_ returns unit rcond on success");
    }
}

int main(void) {
    srand(42);
    test_sbcon_basic();
    print_test_summary("sbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
