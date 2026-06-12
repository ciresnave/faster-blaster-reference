/* Deterministic tests for cgtcon_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_cgtcon_basic(void) {
    TEST_SUITE("cgtcon_ basic");

    TEST_CASE("Invalid norm is rejected");
    {
        char norm = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "cgtcon_ rejects invalid norm");
    }

    TEST_CASE("Negative n is rejected");
    {
        char norm = '1';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-2, info, "cgtcon_ rejects negative n");
    }

    TEST_CASE("N equals zero quick return sets rcond to one");
    {
        char norm = '1';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cgtcon_ quick return succeeds");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "cgtcon_ quick return sets rcond to one");
    }

    TEST_CASE("Negative anorm is rejected");
    {
        char norm = '1';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-8, info, "cgtcon_ rejects negative anorm");
    }

    TEST_CASE("One by one exact estimate");
    {
        char norm = '1';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cgtcon_ 1x1 estimate succeeds");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0E-6F, "cgtcon_ exact 1x1 estimate");
    }

    TEST_CASE("2x2 coupled factorization yields the exact reciprocal one-norm condition estimate");
    {
        char norm = '1';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float anorm = 5.0F + sqrtf(2.0F);
        float rcond = -1.0F;
        float _Complex dl[1] = {1.0F + 1.0F * (_Complex_I)};
        float _Complex d[2] = {4.0F, 5.0F};
        float _Complex du[1] = {1.0F - 1.0F * (_Complex_I)};
        float _Complex du2[1] = {0.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        const float expected_rcond = 18.0F / (anorm * anorm);

        cgttrf_(&n, dl, d, du, du2, ipiv, &info);
        ASSERT_EQ_INT(0, info, "cgttrf factorization for cgtcon_");

        info = -1;
        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cgtcon_ 2x2 estimate succeeds");
        ASSERT_EQ_FLT(rcond, expected_rcond, 1.0E-5F, "cgtcon_ exact 2x2 estimate");
    }
}

int main(void) {
    srand(42);
    test_cgtcon_basic();
    print_test_summary("cgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
