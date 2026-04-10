/* Test for dbdsdc_ */
#include "../test_common.h"

extern void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt,
                    double *q, int *iq, double *work, int *iwork, int *info);

static void test_dbdsdc_basic(void) {
    TEST_SUITE("dbdsdc_ basic");

    TEST_CASE("Rejects unsupported COMPQ modes");
    {
        char uplo = 'U';
        char compq = 'I';
        int n = 2;
        int ldu = 1;
        int ldvt = 1;
        int info = 0;
        double d[2] = {3.0, 1.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        double vt[1] = {0.0};
        double q[1] = {0.0};
        double work[2] = {9.0, 9.0};
        int iq[1] = {7};
        int iwork[2] = {5, 5};

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(-2, info, "dbdsdc invalid COMPQ info");
    }

    TEST_CASE("Rejects negative sizes");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = -1;
        int ldu = 1;
        int ldvt = 1;
        int info = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        double vt[1] = {0.0};
        double q[1] = {0.0};
        double work[1] = {0.0};
        int iq[1] = {0};
        int iwork[1] = {0};

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "dbdsdc negative n info");
    }

    TEST_CASE("Computes sorted singular values with COMPQ='N'");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 2;
        int ldu = 1;
        int ldvt = 1;
        int info = -1;
        double d[2] = {3.0, 1.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        double vt[1] = {0.0};
        double q[1] = {0.0};
        double work[4] = {11.0, 0.0, 0.0, 0.0};
        int iq[1] = {9};
        int iwork[2] = {8, 8};

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dbdsdc success info");
        ASSERT_EQ_DBL(1.0, d[0], 1.0e-12, "dbdsdc smallest singular value");
        ASSERT_EQ_DBL(3.0, d[1], 1.0e-12, "dbdsdc largest singular value");
        ASSERT_EQ_INT(0, iq[0], "dbdsdc iq cleared");
        ASSERT_EQ_INT(0, iwork[0], "dbdsdc iwork cleared");
        ASSERT_EQ_DBL(0.0, work[0], 0.0, "dbdsdc work flag cleared");
    }
}

int main(void) {
    srand(42);
    test_dbdsdc_basic();
    print_test_summary("dbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
