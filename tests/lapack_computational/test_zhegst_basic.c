#include "../test_common.h"

extern void zhegst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    int *info);

static double _Complex make_hcd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhegst_basic(void) {
    TEST_SUITE("zhegst_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        double _Complex a[4] = {make_hcd(2.0, 0.0), make_hcd(1.0, -1.0), make_hcd(1.0, 1.0), make_hcd(3.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {make_hcd(1.0, 0.0), make_hcd(0.0, 0.0), make_hcd(0.0, 0.0), make_hcd(2.0, 0.0)};
        int ldb = 2;
        int info = 0;

        zhegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -2, "zhegst invalid uplo");
    }

    TEST_CASE("Upper type 1 reduces Hermitian matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {make_hcd(2.0, 0.0),  make_hcd(1.0, -1.0), make_hcd(3.0, 3.0),
                                make_hcd(1.0, 1.0),  make_hcd(8.0, 0.0),  make_hcd(2.0, 2.0),
                                make_hcd(3.0, -3.0), make_hcd(2.0, -2.0), make_hcd(18.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_hcd(1.0, 0.0), make_hcd(0.0, 0.0), make_hcd(0.0, 0.0),
                                make_hcd(0.0, 0.0), make_hcd(2.0, 0.0), make_hcd(0.0, 0.0),
                                make_hcd(0.0, 0.0), make_hcd(0.0, 0.0), make_hcd(3.0, 0.0)};
        int ldb = 3;
        int info = -1;

        zhegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zhegst upper type1 info");
        ASSERT_EQ_DBL(creal(a[1]), 0.5, 1.0E-12, "zhegst upper type1 a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), -0.5, 1.0E-12, "zhegst upper type1 a10 imag");
        ASSERT_EQ_DBL(creal(a[3]), 0.5, 1.0E-12, "zhegst upper type1 a01 real");
        ASSERT_EQ_DBL(cimag(a[3]), 0.5, 1.0E-12, "zhegst upper type1 a01 imag");
    }

    TEST_CASE("Lower type 2 multiplies Hermitian matrix");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        double _Complex a[9] = {make_hcd(2.0, 0.0),  make_hcd(1.0, -1.0), make_hcd(3.0, 3.0),
                                make_hcd(1.0, 1.0),  make_hcd(8.0, 0.0),  make_hcd(2.0, 2.0),
                                make_hcd(3.0, -3.0), make_hcd(2.0, -2.0), make_hcd(18.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_hcd(1.0, 0.0), make_hcd(0.0, 0.0), make_hcd(0.0, 0.0),
                                make_hcd(0.0, 0.0), make_hcd(2.0, 0.0), make_hcd(0.0, 0.0),
                                make_hcd(0.0, 0.0), make_hcd(0.0, 0.0), make_hcd(3.0, 0.0)};
        int ldb = 3;
        int info = -1;

        zhegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zhegst lower type2 info");
        ASSERT_EQ_DBL(creal(a[1]), 2.0, 1.0E-12, "zhegst lower type2 a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), -2.0, 1.0E-12, "zhegst lower type2 a10 imag");
        ASSERT_EQ_DBL(creal(a[3]), 2.0, 1.0E-12, "zhegst lower type2 a01 real");
        ASSERT_EQ_DBL(cimag(a[3]), 2.0, 1.0E-12, "zhegst lower type2 a01 imag");
    }
}

int main(void) {
    srand(42);
    test_zhegst_basic();
    print_test_summary("zhegst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
