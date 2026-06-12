/* Deterministic tests for zgtrfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zgtrfs_basic(void) {
    TEST_SUITE("zgtrfs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {4.0};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-1, info, "zgtrfs_ rejects invalid trans");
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
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {4.0};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-2, info, "zgtrfs_ rejects negative n");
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
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {4.0};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-3, info, "zgtrfs_ rejects negative nrhs");
    }

    TEST_CASE("Too-small ldb is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 0;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {4.0};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-13, info, "zgtrfs_ rejects too-small ldb");
    }

    TEST_CASE("Too-small ldx is rejected");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 0;
        int info = 0;
        int ipiv[1] = {1};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {4.0};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-15, info, "zgtrfs_ rejects too-small ldx");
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
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {4.0};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {4.0};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {8.0};
        double _Complex x[1] = {2.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(0, info, "zgtrfs_ quick return succeeds");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zgtrfs_ quick return zeros ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zgtrfs_ quick return zeros berr");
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
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {1.0 + 2.0 * (_Complex_I)};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {1.0 + 2.0 * (_Complex_I)};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {4.0 + 3.0 * (_Complex_I)};
        double _Complex x[1] = {2.0 - 1.0 * (_Complex_I)};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(0, info, "zgtrfs_ exact solve succeeds");
        ASSERT_EQ_DBL(__real__(x[0]), 2.0, 1.0E-12, "zgtrfs_ leaves exact solution real part unchanged");
        ASSERT_EQ_DBL(__imag__(x[0]), -1.0, 1.0E-12, "zgtrfs_ leaves exact solution imaginary part unchanged");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zgtrfs_ exact solution has zero ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zgtrfs_ exact solution has zero berr");
    }

    TEST_CASE("Inexact conjugate-transpose solution is corrected");
    {
        char trans = 'C';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex dl[1] = {0.0};
        double _Complex d[1] = {1.0 + 2.0 * (_Complex_I)};
        double _Complex du[1] = {0.0};
        double _Complex dlf[1] = {0.0};
        double _Complex df[1] = {1.0 + 2.0 * (_Complex_I)};
        double _Complex duf[1] = {0.0};
        double _Complex du2[1] = {0.0};
        double _Complex b[1] = {-5.0 * (_Complex_I)};
        double _Complex x[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(0, info, "zgtrfs_ refinement succeeds");
        ASSERT_EQ_DBL(__real__(x[0]), 2.0, 1.0E-12, "zgtrfs_ corrects the real part");
        ASSERT_EQ_DBL(__imag__(x[0]), -1.0, 1.0E-12, "zgtrfs_ corrects the imaginary part");
        ASSERT_EQ_DBL(ferr[0], 1.0, 1.0E-12, "zgtrfs_ reports full relative correction");
        ASSERT_EQ_DBL(berr[0], 1.0, 1.0E-12, "zgtrfs_ reports maximal backward error");
    }
}

int main(void) {
    srand(42);
    test_zgtrfs_basic();
    print_test_summary("zgtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
