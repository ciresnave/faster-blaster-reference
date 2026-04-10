#include "../test_common.h"

extern void dsygst_(int *itype, char *uplo, int *n, double *a, int *lda, const double *b, int *ldb, int *info);

static void test_dsygst_basic(void) {
    TEST_SUITE("dsygst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 3.0};
        int lda = 2;
        double b[4] = {1.0, 0.0, 0.0, 2.0};
        int ldb = 2;
        int info = 0;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "dsygst invalid itype");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 3.0};
        int lda = 1;
        double b[4] = {1.0, 0.0, 0.0, 2.0};
        int ldb = 2;
        int info = 0;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -5, "dsygst invalid lda");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 0;
        double a[1] = {0.0};
        int lda = 1;
        double b[1] = {1.0};
        int ldb = 1;
        int info = -1;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dsygst quick return info");
    }

    TEST_CASE("Upper type 1 reduces symmetric matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 3.0, 1.0, 8.0, 2.0, 3.0, 2.0, 18.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        int ldb = 3;
        int info = -1;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dsygst upper type1 info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dsygst upper type1 a00");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0E-12, "dsygst upper type1 a10");
        ASSERT_EQ_DBL(a[2], 1.0, 1.0E-12, "dsygst upper type1 a20");
        ASSERT_EQ_DBL(a[4], 2.0, 1.0E-12, "dsygst upper type1 a11");
        ASSERT_EQ_DBL(a[5], 1.0 / 3.0, 1.0E-12, "dsygst upper type1 a21");
        ASSERT_EQ_DBL(a[8], 2.0, 1.0E-12, "dsygst upper type1 a22");
    }

    TEST_CASE("Lower type 2 multiplies by factor");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        double a[9] = {2.0, 1.0, 3.0, 1.0, 8.0, 2.0, 3.0, 2.0, 18.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        int ldb = 3;
        int info = -1;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dsygst lower type2 info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dsygst lower type2 a00");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0E-12, "dsygst lower type2 a10");
        ASSERT_EQ_DBL(a[2], 9.0, 1.0E-12, "dsygst lower type2 a20");
        ASSERT_EQ_DBL(a[4], 32.0, 1.0E-12, "dsygst lower type2 a11");
        ASSERT_EQ_DBL(a[5], 12.0, 1.0E-12, "dsygst lower type2 a21");
        ASSERT_EQ_DBL(a[8], 162.0, 1.0E-12, "dsygst lower type2 a22");
    }

    TEST_CASE("Upper type 3 uses distinct branch");
    {
        int itype = 3;
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 3.0, 1.0, 8.0, 2.0, 3.0, 2.0, 18.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        int ldb = 3;
        int info = -1;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dsygst upper type3 info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dsygst upper type3 a00");
        ASSERT_EQ_DBL(a[3], 2.0, 1.0E-12, "dsygst upper type3 a01");
        ASSERT_EQ_DBL(a[6], 9.0, 1.0E-12, "dsygst upper type3 a02");
    }
}

int main(void) {
    srand(42);
    test_dsygst_basic();
    print_test_summary("dsygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
