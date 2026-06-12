#include "../test_common.h"

extern void zbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double _Complex *u, int *ldu,
                    double _Complex *vt, int *ldvt, double *q, int *iq, double *work, int *iwork, int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zbdsdc_basic(void) {
    TEST_SUITE("zbdsdc_ basic");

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
        double _Complex u[1] = {make_cd(0.0, 0.0)};
        double _Complex vt[1] = {make_cd(0.0, 0.0)};
        double q[1] = {0.0};
        double work[2] = {9.0, 9.0};
        int iq[1] = {7};
        int iwork[2] = {5, 5};

        zbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(-2, info, "zbdsdc invalid COMPQ info");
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
        double _Complex u[1] = {make_cd(0.0, 0.0)};
        double _Complex vt[1] = {make_cd(0.0, 0.0)};
        double q[1] = {0.0};
        double work[1] = {0.0};
        int iq[1] = {0};
        int iwork[1] = {0};

        zbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(-3, info, "zbdsdc negative n info");
    }

    TEST_CASE("Quick return for n=0 clears scratch state");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 0;
        int ldu = 1;
        int ldvt = 1;
        int info = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex u[1] = {make_cd(1.0, 0.0)};
        double _Complex vt[1] = {make_cd(1.0, 0.0)};
        double q[1] = {2.0};
        double work[1] = {11.0};
        int iq[1] = {9};
        int iwork[1] = {8};

        zbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "zbdsdc n=0 info");
        ASSERT_EQ_INT(0, iq[0], "zbdsdc n=0 iq cleared");
        ASSERT_EQ_INT(0, iwork[0], "zbdsdc n=0 iwork cleared");
        ASSERT_EQ_DBL(0.0, work[0], 0.0, "zbdsdc n=0 work cleared");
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
        double _Complex u[1] = {make_cd(0.0, 0.0)};
        double _Complex vt[1] = {make_cd(0.0, 0.0)};
        double q[1] = {0.0};
        double work[4] = {11.0, 0.0, 0.0, 0.0};
        int iq[1] = {9};
        int iwork[2] = {8, 8};

        zbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "zbdsdc success info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zbdsdc smallest singular value");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zbdsdc largest singular value");
        ASSERT_EQ_INT(0, iq[0], "zbdsdc iq cleared");
        ASSERT_EQ_INT(0, iwork[0], "zbdsdc iwork cleared");
        ASSERT_EQ_DBL(0.0, work[0], 0.0, "zbdsdc work flag cleared");
    }
}

int main(void) {
    srand(42);
    test_zbdsdc_basic();
    print_test_summary("zbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
