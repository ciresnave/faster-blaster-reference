#include "../test_common.h"
#include <blas_reference.h>

static void test_dbdsdc_basic(void) {
    TEST_SUITE("dbdsdc_ basic");

    TEST_CASE("Rejects invalid COMPQ");
    {
        char uplo = 'U';
        char compq = 'X';
        int n = 1;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double u[1] = {9.0};
        int ldu = 1;
        double vt[1] = {8.0};
        int ldvt = 1;
        double q[1] = {7.0};
        int iq[1] = {-1};
        double work[1] = {6.0};
        int iwork[1] = {-2};
        int info = 0;

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "dbdsdc invalid compq info");
    }

    TEST_CASE("Rejects negative N");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        int ldu = 1;
        double vt[1] = {0.0};
        int ldvt = 1;
        double q[1] = {0.0};
        int iq[1] = {0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "dbdsdc negative n info");
    }

    TEST_CASE("n=0 quick-return zeroes scratch markers only");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 0;
        double d[1] = {NAN};
        double e[1] = {-0.0};
        double u[1] = {11.0};
        int ldu = 1;
        double vt[1] = {22.0};
        int ldvt = 1;
        double q[1] = {33.0};
        int iq[1] = {7};
        double work[1] = {INFINITY};
        int iwork[1] = {9};
        int info = -123;
        const double expected_d[1] = {NAN};
        const double expected_e[1] = {-0.0};
        const double expected_u[1] = {11.0};
        const double expected_vt[1] = {22.0};
        const double expected_q[1] = {33.0};

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "dbdsdc n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "dbdsdc preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "dbdsdc preserves e");
        ASSERT_TRUE(compare_double_array_ieee(u, expected_u, 1, 0.0), "dbdsdc preserves u");
        ASSERT_TRUE(compare_double_array_ieee(vt, expected_vt, 1, 0.0), "dbdsdc preserves vt");
        ASSERT_TRUE(compare_double_array_ieee(q, expected_q, 1, 0.0), "dbdsdc preserves q");
        ASSERT_EQ_INT(iq[0], 0, "dbdsdc zeroes iq");
        ASSERT_EQ_INT(iwork[0], 0, "dbdsdc zeroes iwork");
        ASSERT_EQ_DBL(work[0], 0.0, 0.0, "dbdsdc zeroes work[0]");
    }

    TEST_CASE("Diagonal 2x2 delegates to dbdsqr and sorts singular values");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 2;
        double d[2] = {-3.0, 1.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        int ldu = 1;
        double vt[1] = {0.0};
        int ldvt = 1;
        double q[1] = {55.0};
        int iq[1] = {12};
        double work[2] = {99.0, -4.0};
        int iwork[1] = {13};
        int info = -1;

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "dbdsdc 2x2 info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "dbdsdc smallest singular value");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dbdsdc largest singular value");
        ASSERT_EQ_INT(iq[0], 0, "dbdsdc 2x2 iq");
        ASSERT_EQ_INT(iwork[0], 0, "dbdsdc 2x2 iwork");
        ASSERT_EQ_DBL(work[0], 0.0, 0.0, "dbdsdc 2x2 work[0]");
    }
}

int main(void) {
    srand(42);
    test_dbdsdc_basic();
    print_test_summary("dbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}