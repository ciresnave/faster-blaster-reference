#include "../test_common.h"

extern void ssygst_(int *itype, char *uplo, int *n, float *a, int *lda, const float *b, int *ldb, int *info);

static void test_ssygst_basic(void) {
    TEST_SUITE("ssygst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 3.0F};
        int lda = 2;
        float b[4] = {1.0F, 0.0F, 0.0F, 2.0F};
        int ldb = 2;
        int info = 0;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "ssygst invalid itype");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 3.0F};
        int lda = 1;
        float b[4] = {1.0F, 0.0F, 0.0F, 2.0F};
        int ldb = 2;
        int info = 0;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -5, "ssygst invalid lda");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 0;
        float a[1] = {0.0F};
        int lda = 1;
        float b[1] = {1.0F};
        int ldb = 1;
        int info = -1;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssygst quick return info");
    }

    TEST_CASE("Upper type 1 reduces symmetric matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 3.0F, 1.0F, 8.0F, 2.0F, 3.0F, 2.0F, 18.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        int ldb = 3;
        int info = -1;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssygst upper type1 info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "ssygst upper type1 a00");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0E-6F, "ssygst upper type1 a10");
        ASSERT_EQ_FLT(a[2], 1.0F, 1.0E-6F, "ssygst upper type1 a20");
        ASSERT_EQ_FLT(a[4], 2.0F, 1.0E-6F, "ssygst upper type1 a11");
        ASSERT_EQ_FLT(a[5], 1.0F / 3.0F, 1.0E-6F, "ssygst upper type1 a21");
        ASSERT_EQ_FLT(a[8], 2.0F, 1.0E-6F, "ssygst upper type1 a22");
    }

    TEST_CASE("Lower type 2 multiplies by factor");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 3.0F, 1.0F, 8.0F, 2.0F, 3.0F, 2.0F, 18.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        int ldb = 3;
        int info = -1;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssygst lower type2 info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "ssygst lower type2 a00");
        ASSERT_EQ_FLT(a[1], 2.0F, 1.0E-6F, "ssygst lower type2 a10");
        ASSERT_EQ_FLT(a[2], 9.0F, 1.0E-6F, "ssygst lower type2 a20");
        ASSERT_EQ_FLT(a[4], 32.0F, 1.0E-6F, "ssygst lower type2 a11");
        ASSERT_EQ_FLT(a[5], 12.0F, 1.0E-6F, "ssygst lower type2 a21");
        ASSERT_EQ_FLT(a[8], 162.0F, 1.0E-6F, "ssygst lower type2 a22");
    }

    TEST_CASE("Upper type 3 uses distinct branch");
    {
        int itype = 3;
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 3.0F, 1.0F, 8.0F, 2.0F, 3.0F, 2.0F, 18.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        int ldb = 3;
        int info = -1;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssygst upper type3 info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "ssygst upper type3 a00");
        ASSERT_EQ_FLT(a[3], 2.0F, 1.0E-6F, "ssygst upper type3 a01");
        ASSERT_EQ_FLT(a[6], 9.0F, 1.0E-6F, "ssygst upper type3 a02");
    }
}

int main(void) {
    srand(42);
    test_ssygst_basic();
    print_test_summary("ssygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
