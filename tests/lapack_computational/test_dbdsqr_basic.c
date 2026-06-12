#include "../test_common.h"
#include <blas_reference.h>

static void test_dbdsqr_basic(void) {
    TEST_SUITE("dbdsqr_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        char uplo = 'X';
        int n = 1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double vt[1] = {0.0};
        int ldvt = 1;
        double u[1] = {0.0};
        int ldu = 1;
        double c[1] = {0.0};
        int ldc = 1;
        double work[1] = {0.0};
        int info = 0;

        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, -1, "dbdsqr invalid UPLO info");
    }

    TEST_CASE("Rejects negative N");
    {
        char uplo = 'U';
        int n = -1;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double vt[1] = {0.0};
        int ldvt = 1;
        double u[1] = {0.0};
        int ldu = 1;
        double c[1] = {0.0};
        int ldc = 1;
        double work[1] = {0.0};
        int info = 0;

        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, -2, "dbdsqr negative n info");
    }

    TEST_CASE("Rejects invalid LDVT when vectors requested");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 1;
        int nru = 0;
        int ncc = 0;
        double d[2] = {1.0, 2.0};
        double e[1] = {0.0};
        double vt[1] = {0.0};
        int ldvt = 1;
        double u[1] = {0.0};
        int ldu = 1;
        double c[1] = {0.0};
        int ldc = 1;
        double work[2] = {0.0, 0.0};
        int info = 0;

        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, -9, "dbdsqr invalid ldvt info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'U';
        int n = 0;
        int ncvt = 1;
        int nru = 1;
        int ncc = 1;
        double d[1] = {NAN};
        double e[1] = {-0.0};
        double VT[1] = {11.0};
        int ldvt = 1;
        double U[1] = {-22.0};
        int ldu = 1;
        double C[1] = {33.0};
        int ldc = 1;
        double work[1] = {INFINITY};
        int info = -123;
        const double expected_d[1] = {NAN};
        const double expected_e[1] = {-0.0};
        const double expected_vt[1] = {11.0};
        const double expected_u[1] = {-22.0};
        const double expected_c[1] = {33.0};
        const double expected_work[1] = {INFINITY};

        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, VT, &ldvt, U, &ldu, C, &ldc, work, &info);
        ASSERT_TRUE(info == 0, "dbdsqr_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "dbdsqr_ preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "dbdsqr_ preserves e");
        ASSERT_TRUE(compare_double_array_ieee(VT, expected_vt, 1, 0.0), "dbdsqr_ preserves VT");
        ASSERT_TRUE(compare_double_array_ieee(U, expected_u, 1, 0.0), "dbdsqr_ preserves U");
        ASSERT_TRUE(compare_double_array_ieee(C, expected_c, 1, 0.0), "dbdsqr_ preserves C");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dbdsqr_ preserves work");
    }

    TEST_CASE("1x1 normalizes sign and initializes requested vectors");
    {
        char uplo = 'L';
        int n = 1;
        int ncvt = 1;
        int nru = 1;
        int ncc = 0;
        double d[1] = {-3.0};
        double e[1] = {7.0};
        double vt[1] = {-9.0};
        int ldvt = 1;
        double u[1] = {4.0};
        int ldu = 1;
        double c[1] = {2.0};
        int ldc = 1;
        double work[1] = {0.0};
        int info = -1;

        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, 0, "dbdsqr 1x1 info");
        ASSERT_EQ_DBL(d[0], 3.0, 0.0, "dbdsqr 1x1 singular value");
        ASSERT_EQ_DBL(vt[0], 1.0, 0.0, "dbdsqr 1x1 VT identity");
        ASSERT_EQ_DBL(u[0], 1.0, 0.0, "dbdsqr 1x1 U identity");
        ASSERT_EQ_DBL(e[0], 7.0, 0.0, "dbdsqr 1x1 preserves e");
    }

    TEST_CASE("Diagonal 2x2 returns sorted nonnegative singular values");
    {
        char uplo = 'U';
        int n = 2;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[2] = {-3.0, 1.0};
        double e[1] = {0.0};
        double vt[1] = {0.0};
        int ldvt = 1;
        double u[1] = {0.0};
        int ldu = 1;
        double c[1] = {0.0};
        int ldc = 1;
        double work[2] = {0.0, 0.0};
        int info = -1;

        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(info, 0, "dbdsqr 2x2 info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "dbdsqr smallest singular value");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dbdsqr largest singular value");
    }
}

int main(void) {
    srand(42);
    test_dbdsqr_basic();
    print_test_summary("dbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
