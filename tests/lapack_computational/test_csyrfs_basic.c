#include "../test_common.h"
#include <blas_reference.h>

static void test_csyrfs_basic(void) {
    TEST_SUITE("csyrfs_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {2.0F + (0.0F * _Complex_I)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -1, "csyrfs rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {2.0F + (0.0F * _Complex_I)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -2, "csyrfs rejects negative n");

        n = 1;
        nrhs = -1;
        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -3, "csyrfs rejects negative nrhs");
    }

    TEST_CASE("Invalid leading dimensions are rejected");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        float _Complex a[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex af[4] = {4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                5.0F + (0.0F * _Complex_I)};
        float _Complex b[2] = {8.0F + (0.0F * _Complex_I), 10.0F + (0.0F * _Complex_I)};
        float _Complex x[2] = {2.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float rwork[2] = {0.0F, 0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -5, "csyrfs rejects too-small lda");

        lda = 2;
        ldaf = 1;
        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -7, "csyrfs rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -10, "csyrfs rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -12, "csyrfs rejects too-small ldx");
    }

    TEST_CASE("Quick return zeros error estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "csyrfs quick return info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "csyrfs quick return ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "csyrfs quick return berr");
    }

    TEST_CASE("Exact 1x1 diagonal solution reports zero error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F};
        float _Complex af[1] = {4.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "csyrfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "csyrfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "csyrfs backward error");
    }

    TEST_CASE("Inexact 1x1 solution is corrected");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "csyrfs correction info");
        ASSERT_EQ_FLT(__real__ x[0], 2.0F, 1.0E-5F, "csyrfs corrects real part");
        ASSERT_EQ_FLT(__imag__ x[0], 0.0F, 1.0E-5F, "csyrfs corrects imag part");
        ASSERT_EQ_FLT(ferr[0], 1.0F, 1.0E-5F, "csyrfs reports full relative correction");
        ASSERT_EQ_FLT(berr[0], 1.0F, 1.0E-5F, "csyrfs reports maximal backward error");
    }

    TEST_CASE("Singular factor solve is surfaced as failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0.0F + (0.0F * _Complex_I)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        csyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "csyrfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_csyrfs_basic();
    print_test_summary("csyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
