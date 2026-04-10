#include "../test_common.h"

extern void dspgst_(int *itype, char *uplo, int *n, double *ap, double *bp, int *info);

static void test_dspgst_basic(void) {
    TEST_SUITE("dspgst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        double ap[3] = {2.0, 1.0, 8.0};
        double bp[3] = {1.0, 0.0, 2.0};
        int info = 0;

        dspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -1, "dspgst invalid itype");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        double ap[3] = {2.0, 1.0, 8.0};
        double bp[3] = {1.0, 0.0, 2.0};
        int info = 0;

        dspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -2, "dspgst invalid uplo");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 0;
        double ap[1] = {0.0};
        double bp[1] = {1.0};
        int info = -1;

        dspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "dspgst quick return info");
    }

    TEST_CASE("Upper packed type 1 reduces full matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 1.0, 8.0, 3.0, 2.0, 18.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 3.0};
        int info = -1;

        dspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "dspgst upper type1 info");
        ASSERT_EQ_DBL(ap[0], 2.0, 1.0E-12, "dspgst upper type1 diag 0");
        ASSERT_EQ_DBL(ap[1], 0.5, 1.0E-12, "dspgst upper type1 offdiag 01");
        ASSERT_EQ_DBL(ap[2], 2.0, 1.0E-12, "dspgst upper type1 diag 1");
        ASSERT_EQ_DBL(ap[3], 1.0, 1.0E-12, "dspgst upper type1 offdiag 02");
        ASSERT_EQ_DBL(ap[4], 1.0 / 3.0, 1.0E-12, "dspgst upper type1 offdiag 12");
        ASSERT_EQ_DBL(ap[5], 2.0, 1.0E-12, "dspgst upper type1 diag 2");
    }

    TEST_CASE("Lower packed type 2 multiplies by factor");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        double ap[6] = {2.0, 1.0, 3.0, 8.0, 2.0, 18.0};
        double bp[6] = {1.0, 0.0, 0.0, 2.0, 0.0, 3.0};
        int info = -1;

        dspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "dspgst lower type2 info");
        ASSERT_EQ_DBL(ap[0], 2.0, 1.0E-12, "dspgst lower type2 diag 0");
        ASSERT_EQ_DBL(ap[1], 2.0, 1.0E-12, "dspgst lower type2 offdiag 10");
        ASSERT_EQ_DBL(ap[2], 9.0, 1.0E-12, "dspgst lower type2 offdiag 20");
        ASSERT_EQ_DBL(ap[3], 32.0, 1.0E-12, "dspgst lower type2 diag 1");
        ASSERT_EQ_DBL(ap[4], 12.0, 1.0E-12, "dspgst lower type2 offdiag 21");
        ASSERT_EQ_DBL(ap[5], 162.0, 1.0E-12, "dspgst lower type2 diag 2");
    }
}

int main(void) {
    srand(42);
    test_dspgst_basic();
    print_test_summary("dspgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
