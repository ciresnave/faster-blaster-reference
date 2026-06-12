/* Deterministic tests for cgtrfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cgtrfs_basic(void) {
    TEST_SUITE("cgtrfs_ basic");

    TEST_CASE("Invalid trans is rejected");
    {
        char trans = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {4.0F};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-1, info, "cgtrfs_ rejects invalid trans");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {4.0F};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-2, info, "cgtrfs_ rejects negative n");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {4.0F};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-3, info, "cgtrfs_ rejects negative nrhs");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {4.0F};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-13, info, "cgtrfs_ rejects too-small ldb");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {4.0F};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(-15, info, "cgtrfs_ rejects too-small ldx");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {4.0F};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {4.0F};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(0, info, "cgtrfs_ quick return succeeds");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "cgtrfs_ quick return zeros ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "cgtrfs_ quick return zeros berr");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {1.0F + 2.0F * (_Complex_I)};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {1.0F + 2.0F * (_Complex_I)};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {4.0F + 3.0F * (_Complex_I)};
        float _Complex x[1] = {2.0F - 1.0F * (_Complex_I)};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(0, info, "cgtrfs_ exact solve succeeds");
        ASSERT_EQ_FLT(__real__(x[0]), 2.0F, 1.0E-5F, "cgtrfs_ leaves exact solution real part unchanged");
        ASSERT_EQ_FLT(__imag__(x[0]), -1.0F, 1.0E-5F, "cgtrfs_ leaves exact solution imaginary part unchanged");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "cgtrfs_ exact solution has zero ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "cgtrfs_ exact solution has zero berr");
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
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex dl[1] = {0.0F};
        float _Complex d[1] = {1.0F + 2.0F * (_Complex_I)};
        float _Complex du[1] = {0.0F};
        float _Complex dlf[1] = {0.0F};
        float _Complex df[1] = {1.0F + 2.0F * (_Complex_I)};
        float _Complex duf[1] = {0.0F};
        float _Complex du2[1] = {0.0F};
        float _Complex b[1] = {-5.0F * (_Complex_I)};
        float _Complex x[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgtrfs_(&trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork,
                &info);

        ASSERT_EQ_INT(0, info, "cgtrfs_ refinement succeeds");
        ASSERT_EQ_FLT(__real__(x[0]), 2.0F, 1.0E-5F, "cgtrfs_ corrects the real part");
        ASSERT_EQ_FLT(__imag__(x[0]), -1.0F, 1.0E-5F, "cgtrfs_ corrects the imaginary part");
        ASSERT_EQ_FLT(ferr[0], 1.0F, 1.0E-5F, "cgtrfs_ reports full relative correction");
        ASSERT_EQ_FLT(berr[0], 1.0F, 1.0E-5F, "cgtrfs_ reports maximal backward error");
    }
}

int main(void) {
    srand(42);
    test_cgtrfs_basic();
    print_test_summary("cgtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
