/* Deterministic tests for sgtrfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgtrfs_basic(void) {
    TEST_SUITE("sgtrfs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {4.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-1, info, "sgtrfs_ rejects invalid trans");
    }

    TEST_CASE("Negative n is rejected");
    {
        char trans = 'N';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {4.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-2, info, "sgtrfs_ rejects negative n");
    }

    TEST_CASE("Negative nrhs is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {4.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-3, info, "sgtrfs_ rejects negative nrhs");
    }

    TEST_CASE("Too-small ldb is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        int iwork[2] = {0, 0};
        float dl[1] = {0.5F};
        float d[2] = {2.0F, 3.0F};
        float du[1] = {4.0F};
        float dlf[1] = {0.5F};
        float df[2] = {2.0F, 3.0F};
        float duf[1] = {4.0F};
        float du2[1] = {0.0F};
        float b[2] = {10.0F, 11.0F};
        float x[2] = {0.0F, 0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-13, info, "sgtrfs_ rejects too-small ldb");
    }

    TEST_CASE("Too-small ldx is rejected");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        int iwork[2] = {0, 0};
        float dl[1] = {0.5F};
        float d[2] = {2.0F, 3.0F};
        float du[1] = {4.0F};
        float dlf[1] = {0.5F};
        float df[2] = {2.0F, 3.0F};
        float duf[1] = {4.0F};
        float du2[1] = {0.0F};
        float b[2] = {10.0F, 11.0F};
        float x[2] = {0.0F, 0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-15, info, "sgtrfs_ rejects too-small ldx");
    }

    TEST_CASE("Quick return zeros error estimates");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {4.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sgtrfs_ quick return succeeds");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "sgtrfs_ quick return zeros ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "sgtrfs_ quick return zeros berr");
    }

    TEST_CASE("Exact 1x1 solution reports zero error");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {4.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sgtrfs_ exact solve succeeds");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0E-6F, "sgtrfs_ leaves exact solution unchanged");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "sgtrfs_ exact solution has zero ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "sgtrfs_ exact solution has zero berr");
    }

    TEST_CASE("Inexact 1x1 solution is corrected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {4.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        sgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "sgtrfs_ refinement succeeds");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0E-6F, "sgtrfs_ corrects the inexact solution");
        ASSERT_EQ_FLT(ferr[0], 1.0F, 1.0E-6F, "sgtrfs_ reports full relative correction");
        ASSERT_EQ_FLT(berr[0], 1.0F, 1.0E-6F, "sgtrfs_ reports maximal backward error");
    }
}

int main(void) {
    srand(42);
    test_sgtrfs_basic();
    print_test_summary("sgtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
