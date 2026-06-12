#include "../test_common.h"
#include <blas_reference.h>

#include <math.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhprfs_basic(void) {
    TEST_SUITE("zhprfs_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex afp[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};
        double _Complex x[1] = {make_cd(2.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-1, info, "zhprfs invalid uplo");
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
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex afp[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};
        double _Complex x[1] = {make_cd(2.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-2, info, "zhprfs negative n");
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
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex afp[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};
        double _Complex x[1] = {make_cd(2.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-3, info, "zhprfs negative nrhs");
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
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        double _Complex afp[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        double _Complex b[2] = {make_cd(8.0, 0.0), make_cd(4.0, 0.0)};
        double _Complex x[2] = {make_cd(2.0, 0.0), make_cd(2.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0};
        double rwork[2] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-8, info, "zhprfs invalid ldb");

        ldb = 2;
        ldx = 1;
        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(-10, info, "zhprfs invalid ldx");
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
        double _Complex ap[1] = {make_cd(0.0, 0.0)};
        double _Complex afp[1] = {make_cd(0.0, 0.0)};
        double _Complex b[1] = {make_cd(0.0, 0.0)};
        double _Complex x[1] = {make_cd(0.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhprfs n=0 info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "zhprfs n=0 ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "zhprfs n=0 berr");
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
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex afp[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};
        double _Complex x[1] = {make_cd(2.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhprfs nrhs=0 info");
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
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex afp[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};
        double _Complex x[1] = {make_cd(2.0, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhprfs exact info");
        ASSERT_EQ_DBL(2.0, __real__ x[0], 1.0E-12, "zhprfs exact solution real");
        ASSERT_EQ_DBL(0.0, __imag__ x[0], 1.0E-12, "zhprfs exact solution imag");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "zhprfs exact ferr");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "zhprfs exact berr");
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
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex afp[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};
        double _Complex x[1] = {make_cd(1.5, 0.0)};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhprfs corrected info");
        ASSERT_EQ_DBL(2.0, __real__ x[0], 1.0E-12, "zhprfs corrected solution");
        ASSERT_EQ_DBL(0.25, ferr[0], 1.0E-12, "zhprfs corrected ferr");
        ASSERT_EQ_DBL(1.0 / 7.0, berr[0], 1.0E-12, "zhprfs corrected berr");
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
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        double _Complex afp[3] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        double _Complex b[4] = {make_cd(8.0, 0.0), make_cd(4.0, 0.0), make_cd(4.0, 0.0), make_cd(2.0, 0.0)};
        double _Complex x[4] = {make_cd(2.0, 0.0), make_cd(2.0, 0.0), make_cd(1.0, 0.0), make_cd(1.0, 0.0)};
        double ferr[2] = {-1.0, -1.0};
        double berr[2] = {-1.0, -1.0};
        double _Complex work[2] = {0.0};
        double rwork[2] = {0.0};

        zhprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhprfs lower packed info");
        ASSERT_EQ_DBL(0.0, ferr[0], 1.0E-12, "zhprfs lower ferr rhs0");
        ASSERT_EQ_DBL(0.0, ferr[1], 1.0E-12, "zhprfs lower ferr rhs1");
        ASSERT_EQ_DBL(0.0, berr[0], 1.0E-12, "zhprfs lower berr rhs0");
        ASSERT_EQ_DBL(0.0, berr[1], 1.0E-12, "zhprfs lower berr rhs1");
    }
}

int main(void) {
    srand(42);
    test_zhprfs_basic();
    print_test_summary("zhprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
