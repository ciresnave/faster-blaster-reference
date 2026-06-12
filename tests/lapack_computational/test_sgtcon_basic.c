/* Deterministic tests for sgtcon_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgtcon_basic(void) {
    TEST_SUITE("sgtcon_ basic");

    TEST_CASE("Invalid norm is rejected");
    {
        char norm = 'X';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float work[1] = {0.0F};

        sgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "sgtcon_ rejects invalid norm");
    }

    TEST_CASE("Negative n is rejected");
    {
        char norm = '1';
        int n = -1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float work[1] = {0.0F};

        sgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, -2, "sgtcon_ rejects negative n");
    }

    TEST_CASE("Negative anorm is rejected");
    {
        char norm = '1';
        int n = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float anorm = -1.0F;
        float rcond = -1.0F;
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float work[1] = {0.0F};

        sgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, -8, "sgtcon_ rejects negative anorm");
    }

    TEST_CASE("N equals zero quick return sets rcond to one");
    {
        char norm = '1';
        int n = 0;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float work[1] = {0.0F};

        sgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgtcon_ quick return succeeds");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "sgtcon_ quick return sets rcond to one");
    }

    TEST_CASE("One by one estimate uses diagonal magnitude");
    {
        char norm = '1';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float work[1] = {0.0F};

        sgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgtcon_ 1x1 estimate succeeds");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "sgtcon_ 1x1 estimate matches min-diagonal ratio");
    }

    TEST_CASE("Tiny diagonal falls back to floor estimate");
    {
        char norm = 'I';
        int n = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float dl[1] = {0.0F};
        float d[1] = {1.0e-8F};
        float du[1] = {0.0F};
        float du2[1] = {0.0F};
        float work[1] = {0.0F};

        sgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgtcon_ floor estimate succeeds");
        ASSERT_EQ_FLT(rcond, 1.0e-10F, 1.0e-12F, "sgtcon_ uses documented floor for tiny diagonal");
    }
}

int main(void) {
    srand(42);
    test_sgtcon_basic();
    print_test_summary("sgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
