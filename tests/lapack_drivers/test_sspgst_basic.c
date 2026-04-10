#include "../test_common.h"

extern void sspgst_(int *itype, char *uplo, int *n, float *ap, float *bp, int *info);

static void test_sspgst_basic(void) {
    TEST_SUITE("sspgst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        float ap[3] = {2.0F, 1.0F, 8.0F};
        float bp[3] = {1.0F, 0.0F, 2.0F};
        int info = 0;

        sspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -1, "sspgst invalid itype");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        float ap[3] = {2.0F, 1.0F, 8.0F};
        float bp[3] = {1.0F, 0.0F, 2.0F};
        int info = 0;

        sspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -2, "sspgst invalid uplo");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 0;
        float ap[1] = {0.0F};
        float bp[1] = {1.0F};
        int info = -1;

        sspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "sspgst quick return info");
    }

    TEST_CASE("Upper packed type 1 reduces full matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 1.0F, 8.0F, 3.0F, 2.0F, 18.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 3.0F};
        int info = -1;

        sspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "sspgst upper type1 info");
        ASSERT_EQ_FLT(ap[0], 2.0F, 1.0E-6F, "sspgst upper type1 diag 0");
        ASSERT_EQ_FLT(ap[1], 0.5F, 1.0E-6F, "sspgst upper type1 offdiag 01");
        ASSERT_EQ_FLT(ap[2], 2.0F, 1.0E-6F, "sspgst upper type1 diag 1");
        ASSERT_EQ_FLT(ap[3], 1.0F, 1.0E-6F, "sspgst upper type1 offdiag 02");
        ASSERT_EQ_FLT(ap[4], 1.0F / 3.0F, 1.0E-6F, "sspgst upper type1 offdiag 12");
        ASSERT_EQ_FLT(ap[5], 2.0F, 1.0E-6F, "sspgst upper type1 diag 2");
    }

    TEST_CASE("Lower packed type 2 multiplies by factor");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        float ap[6] = {2.0F, 1.0F, 3.0F, 8.0F, 2.0F, 18.0F};
        float bp[6] = {1.0F, 0.0F, 0.0F, 2.0F, 0.0F, 3.0F};
        int info = -1;

        sspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "sspgst lower type2 info");
        ASSERT_EQ_FLT(ap[0], 2.0F, 1.0E-6F, "sspgst lower type2 diag 0");
        ASSERT_EQ_FLT(ap[1], 2.0F, 1.0E-6F, "sspgst lower type2 offdiag 10");
        ASSERT_EQ_FLT(ap[2], 9.0F, 1.0E-6F, "sspgst lower type2 offdiag 20");
        ASSERT_EQ_FLT(ap[3], 32.0F, 1.0E-6F, "sspgst lower type2 diag 1");
        ASSERT_EQ_FLT(ap[4], 12.0F, 1.0E-6F, "sspgst lower type2 offdiag 21");
        ASSERT_EQ_FLT(ap[5], 162.0F, 1.0E-6F, "sspgst lower type2 diag 2");
    }
}

int main(void) {
    srand(42);
    test_sspgst_basic();
    print_test_summary("sspgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
