#include "../test_common.h"
#include <blas_reference.h>

#include <math.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chprfs_basic(void) {
    TEST_SUITE("chprfs_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        float _Complex x[1] = {make_cf(2.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-1, info, "chprfs invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        float _Complex x[1] = {make_cf(2.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-2, info, "chprfs negative n");
    }

    TEST_CASE("Negative nrhs returns argument error");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        float _Complex x[1] = {make_cf(2.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-3, info, "chprfs negative nrhs");
    }

    TEST_CASE("Invalid ldb and ldx are rejected");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float _Complex afp[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float _Complex b[2] = {make_cf(8.0F, 0.0F), make_cf(4.0F, 0.0F)};
        float _Complex x[2] = {make_cf(2.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F};
        float rwork[2] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-8, info, "chprfs invalid ldb");

        ldb = 2;
        ldx = 1;
        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-10, info, "chprfs invalid ldx");
    }

    TEST_CASE("Quick return for n=0 leaves zero estimates");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(0.0F, 0.0F)};
        float _Complex b[1] = {make_cf(0.0F, 0.0F)};
        float _Complex x[1] = {make_cf(0.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chprfs n=0 info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-7F, "chprfs n=0 ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-7F, "chprfs n=0 berr");
    }

    TEST_CASE("Quick return for nrhs=0 succeeds");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 0;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        float _Complex x[1] = {make_cf(2.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chprfs nrhs=0 info");
    }

    TEST_CASE("Exact 1x1 upper-system has zero refinement estimates");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        float _Complex x[1] = {make_cf(2.0F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chprfs exact info");
        ASSERT_EQ_FLT(2.0F, __real__ x[0], 1.0E-6F, "chprfs exact solution real");
        ASSERT_EQ_FLT(0.0F, __imag__ x[0], 1.0E-6F, "chprfs exact solution imag");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-7F, "chprfs exact ferr");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-7F, "chprfs exact berr");
    }

    TEST_CASE("Inexact 1x1 upper-system applies one correction step");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex afp[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};
        float _Complex x[1] = {make_cf(1.5F, 0.0F)};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chprfs corrected info");
        ASSERT_EQ_FLT(2.0F, __real__ x[0], 1.0E-6F, "chprfs corrected solution");
        ASSERT_EQ_FLT(0.25F, ferr[0], 1.0E-6F, "chprfs corrected ferr");
        ASSERT_EQ_FLT(1.0F / 7.0F, berr[0], 1.0E-6F, "chprfs corrected berr");
    }

    TEST_CASE("Exact lower-packed system handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float _Complex afp[3] = {make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float _Complex b[4] = {make_cf(8.0F, 0.0F), make_cf(4.0F, 0.0F), make_cf(4.0F, 0.0F), make_cf(2.0F, 0.0F)};
        float _Complex x[4] = {make_cf(2.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(1.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float ferr[2] = {-1.0F, -1.0F};
        float berr[2] = {-1.0F, -1.0F};
        float _Complex work[2] = {0.0F};
        float rwork[2] = {0.0F};

        chprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chprfs lower packed info");
        ASSERT_EQ_FLT(0.0F, ferr[0], 1.0E-7F, "chprfs lower ferr rhs0");
        ASSERT_EQ_FLT(0.0F, ferr[1], 1.0E-7F, "chprfs lower ferr rhs1");
        ASSERT_EQ_FLT(0.0F, berr[0], 1.0E-7F, "chprfs lower berr rhs0");
        ASSERT_EQ_FLT(0.0F, berr[1], 1.0E-7F, "chprfs lower berr rhs1");
    }
}

int main(void) {
    srand(42);
    test_chprfs_basic();
    print_test_summary("chprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
