/* Deterministic tests for dgtcon_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgtcon_basic(void) {
    TEST_SUITE("dgtcon_ basic");

    TEST_CASE("Invalid norm is rejected");
    {
        char norm = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double anorm = 4.0;
        double rcond = -1.0;
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double work[1] = {0.0};

        dgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "dgtcon_ rejects invalid norm");
    }

    TEST_CASE("Negative n is rejected");
    {
        char norm = '1';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double anorm = 4.0;
        double rcond = -1.0;
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double work[1] = {0.0};

        dgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, -2, "dgtcon_ rejects negative n");
    }

    TEST_CASE("Negative anorm is rejected");
    {
        char norm = '1';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double anorm = -1.0;
        double rcond = -1.0;
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double work[1] = {0.0};

        dgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, -8, "dgtcon_ rejects negative anorm");
    }

    TEST_CASE("N equals zero quick return sets rcond to one");
    {
        char norm = '1';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double anorm = 4.0;
        double rcond = -1.0;
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double work[1] = {0.0};

        dgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgtcon_ quick return succeeds");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dgtcon_ quick return sets rcond to one");
    }

    TEST_CASE("One by one estimate uses diagonal magnitude");
    {
        char norm = '1';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double anorm = 4.0;
        double rcond = -1.0;
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double work[1] = {0.0};

        dgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgtcon_ 1x1 estimate succeeds");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dgtcon_ 1x1 estimate matches min-diagonal ratio");
    }

    TEST_CASE("Tiny diagonal falls back to floor estimate");
    {
        char norm = 'I';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double anorm = 4.0;
        double rcond = -1.0;
        double dl[1] = {0.0};
        double d[1] = {1.0e-14};
        double du[1] = {0.0};
        double du2[1] = {0.0};
        double work[1] = {0.0};

        dgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgtcon_ floor estimate succeeds");
        ASSERT_EQ_DBL(rcond, 1.0e-15, 1.0e-18, "dgtcon_ uses documented floor for tiny diagonal");
    }
}

int main(void) {
    srand(42);
    test_dgtcon_basic();
    print_test_summary("dgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
