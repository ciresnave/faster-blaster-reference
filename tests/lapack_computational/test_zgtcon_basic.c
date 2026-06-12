/* Deterministic tests for zgtcon_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_zgtcon_basic(void) {
    TEST_SUITE("zgtcon_ basic");

    TEST_CASE("Invalid norm is rejected");
    {
        char norm = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex work[1] = {0.0};

        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "zgtcon_ rejects invalid norm");
    }

    TEST_CASE("Negative n is rejected");
    {
        char norm = '1';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex work[1] = {0.0};

        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-2, info, "zgtcon_ rejects negative n");
    }

    TEST_CASE("N equals zero quick return sets rcond to one");
    {
        char norm = '1';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex work[1] = {0.0};

        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zgtcon_ quick return succeeds");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zgtcon_ quick return sets rcond to one");
    }

    TEST_CASE("Negative anorm is rejected");
    {
        char norm = '1';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        double anorm = -1.0;
        double rcond = -1.0;
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex work[1] = {0.0};

        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-8, info, "zgtcon_ rejects negative anorm");
    }

    TEST_CASE("One by one exact estimate");
    {
        char norm = '1';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex work[1] = {0.0};

        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zgtcon_ 1x1 estimate succeeds");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0E-12, "zgtcon_ exact 1x1 estimate");
    }

    TEST_CASE("2x2 coupled factorization yields the exact reciprocal one-norm condition estimate");
    {
        char norm = '1';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double anorm = 5.0 + sqrt(2.0);
        double rcond = -1.0;
        double _Complex dl[1] = {1.0 + 1.0 * (_Complex_I)};
        double _Complex d[2] = {4.0, 5.0};
        double _Complex du[1] = {1.0 - 1.0 * (_Complex_I)};
        double _Complex du2[1] = {0.0};
        double _Complex work[2] = {0.0, 0.0};
        const double expected_rcond = 18.0 / (anorm * anorm);

        zgttrf_(&n, dl, d, du, du2, ipiv, &info);
        ASSERT_EQ_INT(0, info, "zgttrf factorization for zgtcon_");

        info = -1;
        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zgtcon_ 2x2 estimate succeeds");
        ASSERT_EQ_DBL(rcond, expected_rcond, 1.0E-12, "zgtcon_ exact 2x2 estimate");
    }
}

int main(void) {
    srand(42);
    test_zgtcon_basic();
    print_test_summary("zgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
