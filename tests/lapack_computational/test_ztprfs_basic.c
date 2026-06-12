/* Deterministic tests for ztprfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_ztprfs_basic(void) {
    TEST_SUITE("ztprfs_ basic");

    TEST_CASE("invalid dimensions report the documented argument index");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = -1;
        int nrhs = 1;
        double _Complex ap[1] = {make_zc(1.0, 0.0)};
        double _Complex b[1] = {make_zc(2.0, 0.0)};
        int ldb = 1;
        double _Complex x[1] = {make_zc(3.0, 0.0)};
        int ldx = 1;
        double ferr[1] = {4.0};
        double berr[1] = {5.0};
        double _Complex work[1] = {make_zc(6.0, 0.0)};
        double rwork[1] = {7.0};
        int info = 0;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-4, info, "ztprfs_ negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-5, info, "ztprfs_ negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-8, info, "ztprfs_ short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-10, info, "ztprfs_ short ldx info");
    }

    TEST_CASE("zero-size input clears active ferr and berr entries");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 2;
        double _Complex ap[1] = {make_zc(1.0, 0.0)};
        double _Complex b[2] = {make_zc(2.0, 0.0), make_zc(3.0, 0.0)};
        int ldb = 1;
        double _Complex x[2] = {make_zc(4.0, 0.0), make_zc(5.0, 0.0)};
        int ldx = 1;
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-2.0, -2.0};
        double _Complex work[1] = {make_zc(6.0, 0.0)};
        double rwork[1] = {7.0};
        int info = -1;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztprfs_ zero-size info");
        ASSERT_EQ_DBL(0.0, ferr[0], 0.0, "ztprfs_ zero-size ferr[0]");
        ASSERT_EQ_DBL(0.0, ferr[1], 0.0, "ztprfs_ zero-size ferr[1]");
        ASSERT_EQ_DBL(0.0, berr[0], 0.0, "ztprfs_ zero-size berr[0]");
        ASSERT_EQ_DBL(0.0, berr[1], 0.0, "ztprfs_ zero-size berr[1]");
        ASSERT_EQ_DBL(4.0, __real__ x[0], 0.0, "ztprfs_ zero-size preserves x[0]");
        ASSERT_EQ_DBL(0.0, __imag__ x[0], 0.0, "ztprfs_ zero-size preserves imag x[0]");
    }

    TEST_CASE("exact upper-triangular non-transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(1.0, 1.0), make_zc(4.0, 0.0)};
        double _Complex b[2] = {make_zc(4.0, 2.0), make_zc(8.0, 0.0)};
        int ldb = 2;
        double _Complex x[2] = {make_zc(1.0, 0.0), make_zc(2.0, 0.0)};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};
        int info = -1;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztprfs_ upper exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "ztprfs_ upper exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "ztprfs_ upper exact berr");
    }

    TEST_CASE("exact lower-triangular non-transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(3.0, 1.0), make_zc(4.0, 0.0)};
        double _Complex b[2] = {make_zc(2.0, 0.0), make_zc(11.0, 1.0)};
        int ldb = 2;
        double _Complex x[2] = {make_zc(1.0, 0.0), make_zc(2.0, 0.0)};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};
        int info = -1;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztprfs_ lower exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "ztprfs_ lower exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "ztprfs_ lower exact berr");
    }

    TEST_CASE("exact upper-triangular conjugate-transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'C';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(1.0, 1.0), make_zc(4.0, 0.0)};
        double _Complex b[2] = {make_zc(2.0, 0.0), make_zc(9.0, -1.0)};
        int ldb = 2;
        double _Complex x[2] = {make_zc(1.0, 0.0), make_zc(2.0, 0.0)};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};
        int info = -1;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztprfs_ upper conj exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "ztprfs_ upper conj exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "ztprfs_ upper conj exact berr");
    }

    TEST_CASE("exact lower-triangular conjugate-transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'C';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        double _Complex ap[3] = {make_zc(2.0, 0.0), make_zc(3.0, 1.0), make_zc(4.0, 0.0)};
        double _Complex b[2] = {make_zc(8.0, -2.0), make_zc(8.0, 0.0)};
        int ldb = 2;
        double _Complex x[2] = {make_zc(1.0, 0.0), make_zc(2.0, 0.0)};
        int ldx = 2;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};
        int info = -1;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztprfs_ lower conj exact info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0e-12, "ztprfs_ lower conj exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0e-12, "ztprfs_ lower conj exact berr");
    }

    TEST_CASE("singular packed triangular correction solve is surfaced as failure");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        double _Complex ap[1] = {make_zc(0.0, 0.0)};
        double _Complex b[1] = {make_zc(8.0, 0.0)};
        int ldb = 1;
        double _Complex x[1] = {make_zc(0.0, 0.0)};
        int ldx = 1;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {make_zc(0.0, 0.0)};
        double rwork[1] = {0.0};
        int info = -1;

        ztprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(1, info, "ztprfs_ propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_ztprfs_basic();
    print_test_summary("ztprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
