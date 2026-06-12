/* Deterministic tests for ctprfs_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_ctprfs_basic(void) {
    TEST_SUITE("ctprfs_ basic");

    TEST_CASE("invalid dimensions report the documented argument index");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = -1;
        int nrhs = 1;
        float _Complex ap[1] = {make_cf(1.0F, 0.0F)};
        float _Complex b[1] = {make_cf(2.0F, 0.0F)};
        int ldb = 1;
        float _Complex x[1] = {make_cf(3.0F, 0.0F)};
        int ldx = 1;
        float ferr[1] = {4.0F};
        float berr[1] = {5.0F};
        float _Complex work[1] = {make_cf(6.0F, 0.0F)};
        float rwork[1] = {7.0F};
        int info = 0;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-4, info, "ctprfs_ negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-5, info, "ctprfs_ negative nrhs info");

        nrhs = 1;
        ldb = 0;
        info = 0;
        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-8, info, "ctprfs_ short ldb info");

        ldb = 1;
        ldx = 0;
        info = 0;
        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-10, info, "ctprfs_ short ldx info");
    }

    TEST_CASE("zero-size input clears active ferr and berr entries");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 2;
        float _Complex ap[1] = {make_cf(1.0F, 0.0F)};
        float _Complex b[2] = {make_cf(2.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 1;
        float _Complex x[2] = {make_cf(4.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int ldx = 1;
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-2.0F, -2.0F};
        float _Complex work[1] = {make_cf(6.0F, 0.0F)};
        float rwork[1] = {7.0F};
        int info = -1;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctprfs_ zero-size info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 0.0F, "ctprfs_ zero-size ferr[0]");
        ASSERT_EQ_FLT(0.0F, ferr[1], 0.0F, "ctprfs_ zero-size ferr[1]");
        ASSERT_EQ_FLT(0.0F, berr[0], 0.0F, "ctprfs_ zero-size berr[0]");
        ASSERT_EQ_FLT(0.0F, berr[1], 0.0F, "ctprfs_ zero-size berr[1]");
        ASSERT_EQ_FLT(4.0F, __real__ x[0], 0.0F, "ctprfs_ zero-size preserves x[0]");
        ASSERT_EQ_FLT(0.0F, __imag__ x[0], 0.0F, "ctprfs_ zero-size preserves imag x[0]");
    }

    TEST_CASE("exact upper-triangular non-transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(4.0F, 0.0F)};
        float _Complex b[2] = {make_cf(4.0F, 2.0F), make_cf(8.0F, 0.0F)};
        int ldb = 2;
        float _Complex x[2] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};
        int info = -1;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctprfs_ upper exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "ctprfs_ upper exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "ctprfs_ upper exact berr");
    }

    TEST_CASE("exact lower-triangular non-transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(3.0F, 1.0F), make_cf(4.0F, 0.0F)};
        float _Complex b[2] = {make_cf(2.0F, 0.0F), make_cf(11.0F, 1.0F)};
        int ldb = 2;
        float _Complex x[2] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};
        int info = -1;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctprfs_ lower exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "ctprfs_ lower exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "ctprfs_ lower exact berr");
    }

    TEST_CASE("exact upper-triangular conjugate-transposed solution reports zero error");
    {
        char uplo = 'U';
        char trans = 'C';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(4.0F, 0.0F)};
        float _Complex b[2] = {make_cf(2.0F, 0.0F), make_cf(9.0F, -1.0F)};
        int ldb = 2;
        float _Complex x[2] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};
        int info = -1;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctprfs_ upper conj exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "ctprfs_ upper conj exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "ctprfs_ upper conj exact berr");
    }

    TEST_CASE("exact lower-triangular conjugate-transposed solution reports zero error");
    {
        char uplo = 'L';
        char trans = 'C';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(3.0F, 1.0F), make_cf(4.0F, 0.0F)};
        float _Complex b[2] = {make_cf(8.0F, -2.0F), make_cf(8.0F, 0.0F)};
        int ldb = 2;
        float _Complex x[2] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int ldx = 2;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};
        int info = -1;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctprfs_ lower conj exact info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0e-6F, "ctprfs_ lower conj exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0e-6F, "ctprfs_ lower conj exact berr");
    }

    TEST_CASE("singular packed triangular correction solve is surfaced as failure");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        int ldb = 1;
        float _Complex x[1] = {make_cf(0.0F, 0.0F)};
        int ldx = 1;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {make_cf(0.0F, 0.0F)};
        float rwork[1] = {0.0F};
        int info = -1;

        ctprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(1, info, "ctprfs_ propagates correction solve failure");
    }
}

int main(void) {
    srand(42);
    test_ctprfs_basic();
    print_test_summary("ctprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
