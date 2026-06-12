#include "../test_common.h"
#include <blas_reference.h>

static void test_zsyrfs_basic(void) {
    TEST_SUITE("zsyrfs_ basic");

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
        double _Complex a[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {18.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {2.0 + (0.0 * _Complex_I)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -1, "zsyrfs rejects invalid uplo");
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
        double _Complex a[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {18.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {2.0 + (0.0 * _Complex_I)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -2, "zsyrfs rejects negative n");

        n = 1;
        nrhs = -1;
        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -3, "zsyrfs rejects negative nrhs");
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
        double _Complex a[4] = {9.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                16.0 + (0.0 * _Complex_I)};
        double _Complex af[4] = {9.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                 16.0 + (0.0 * _Complex_I)};
        double _Complex b[2] = {18.0 + (0.0 * _Complex_I), 32.0 + (0.0 * _Complex_I)};
        double _Complex x[2] = {2.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double rwork[2] = {0.0, 0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -5, "zsyrfs rejects too-small lda");

        lda = 2;
        ldaf = 1;
        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -7, "zsyrfs rejects too-small ldaf");

        ldaf = 2;
        ldb = 1;
        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -10, "zsyrfs rejects too-small ldb");

        ldb = 2;
        ldx = 1;
        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(info, -12, "zsyrfs rejects too-small ldx");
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
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsyrfs quick return info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zsyrfs quick return ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zsyrfs quick return berr");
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
        double _Complex a[1] = {9.0};
        double _Complex af[1] = {9.0};
        double _Complex b[1] = {18.0};
        double _Complex x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsyrfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0E-12, "zsyrfs forward error");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0E-12, "zsyrfs backward error");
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
        double _Complex a[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {18.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zsyrfs correction info");
        ASSERT_EQ_DBL(__real__ x[0], 2.0, 1.0E-12, "zsyrfs corrects real part");
        ASSERT_EQ_DBL(__imag__ x[0], 0.0, 1.0E-12, "zsyrfs corrects imag part");
        ASSERT_EQ_DBL(ferr[0], 1.0, 1.0E-12, "zsyrfs reports full relative correction");
        ASSERT_EQ_DBL(berr[0], 1.0, 1.0E-12, "zsyrfs reports maximal backward error");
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
        double _Complex a[1] = {9.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {18.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        zsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "zsyrfs propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_zsyrfs_basic();
    print_test_summary("zsyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
