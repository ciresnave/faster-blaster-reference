/* Deterministic tests for dbcon_. */
#include "../test_common.h"

extern void dbcon_(char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *anorm, double *rcond, double *work, int *info);

static void test_dbcon_basic(void) {
    TEST_SUITE("dbcon_ basic");

    TEST_CASE("reports invalid n");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = -1;
        int kd = 0;
        double ab[1] = {0.0};
        int ldab = 1;
        double anorm = 1.0;
        double rcond = 7.0;
        double work[1] = {0.0};
        int info = 99;

        dbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, -4, "dbcon_ reports invalid n");
        ASSERT_EQ_DBL(rcond, 7.0, 0.0, "dbcon_ leaves rcond unchanged on invalid n");
    }

    TEST_CASE("reports short ldab");
    {
        char uplo = 'L';
        char diag = 'U';
        int n = 3;
        int kd = 2;
        double ab[2] = {0.0, 0.0};
        int ldab = 2;
        double anorm = 1.0;
        double rcond = 8.0;
        double work[1] = {0.0};
        int info = 99;

        dbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, -6, "dbcon_ reports short ldab");
        ASSERT_EQ_DBL(rcond, 8.0, 0.0, "dbcon_ leaves rcond unchanged on short ldab");
    }

    TEST_CASE("reports negative anorm");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int kd = 1;
        double ab[4] = {0.0, 0.0, 0.0, 0.0};
        int ldab = 2;
        double anorm = -1.0;
        double rcond = 9.0;
        double work[1] = {0.0};
        int info = 99;

        dbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, -7, "dbcon_ reports negative anorm");
        ASSERT_EQ_DBL(rcond, 9.0, 0.0, "dbcon_ leaves rcond unchanged on negative anorm");
    }

    TEST_CASE("successful inputs return rcond one and info zero");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 0;
        int kd = 0;
        double ab[1] = {0.0};
        int ldab = 1;
        double anorm = 2.0;
        double rcond = -1.0;
        double work[1] = {0.0};
        int info = -1;

        dbcon_(&uplo, &diag, &n, &kd, ab, &ldab, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(info, 0, "dbcon_ clears info on success");
        ASSERT_EQ_DBL(rcond, 1.0, 0.0, "dbcon_ returns unit rcond on success");
    }
}

int main(void) {
    srand(42);
    test_dbcon_basic();
    print_test_summary("dbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
