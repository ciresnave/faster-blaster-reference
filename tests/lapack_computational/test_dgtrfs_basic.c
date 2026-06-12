/* Deterministic tests for dgtrfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgtrfs_basic(void) {
    TEST_SUITE("dgtrfs_ basic");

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
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {4.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-1, info, "dgtrfs_ rejects invalid trans");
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
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {4.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-2, info, "dgtrfs_ rejects negative n");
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
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {4.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-3, info, "dgtrfs_ rejects negative nrhs");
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
        double dl[1] = {0.5};
        double d[2] = {2.0, 3.0};
        double du[1] = {4.0};
        double dlf[1] = {0.5};
        double df[2] = {2.0, 3.0};
        double duf[1] = {4.0};
        double du2[1] = {0.0};
        double b[2] = {10.0, 11.0};
        double x[2] = {0.0, 0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-13, info, "dgtrfs_ rejects too-small ldb");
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
        double dl[1] = {0.5};
        double d[2] = {2.0, 3.0};
        double du[1] = {4.0};
        double dlf[1] = {0.5};
        double df[2] = {2.0, 3.0};
        double duf[1] = {4.0};
        double du2[1] = {0.0};
        double b[2] = {10.0, 11.0};
        double x[2] = {0.0, 0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(-15, info, "dgtrfs_ rejects too-small ldx");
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
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {4.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "dgtrfs_ quick return succeeds");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dgtrfs_ quick return zeros ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dgtrfs_ quick return zeros berr");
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
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {4.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "dgtrfs_ exact solve succeeds");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0E-12, "dgtrfs_ leaves exact solution unchanged");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "dgtrfs_ exact solution has zero ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "dgtrfs_ exact solution has zero berr");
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
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {4.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        dgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "dgtrfs_ refinement succeeds");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0E-12, "dgtrfs_ corrects the inexact solution");
        ASSERT_EQ_DBL(ferr[0], 1.0, 1.0E-12, "dgtrfs_ reports full relative correction");
        ASSERT_EQ_DBL(berr[0], 1.0, 1.0E-12, "dgtrfs_ reports maximal backward error");
    }
}

int main(void) {
    srand(42);
    test_dgtrfs_basic();
    print_test_summary("dgtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
