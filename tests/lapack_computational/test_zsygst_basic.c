#include "../test_common.h"

extern void zsygst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zsygst_basic(void) {
    TEST_SUITE("zsygst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(1.0, 1.0), make_cd(1.0, 1.0), make_cd(3.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        int ldb = 2;
        int info = 0;

        zsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "zsygst invalid itype");
    }

    TEST_CASE("Upper type 1 reduces complex symmetric matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {make_cd(2.0, 0.0),  make_cd(1.0, 1.0),  make_cd(3.0, -3.0),
                                make_cd(1.0, 1.0),  make_cd(8.0, 0.0),  make_cd(2.0, -2.0),
                                make_cd(3.0, -3.0), make_cd(2.0, -2.0), make_cd(18.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, 0.0)};
        int ldb = 3;
        int info = -1;

        zsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zsygst upper type1 info");
        ASSERT_EQ_DBL(creal(a[1]), 0.5, 1.0E-12, "zsygst upper type1 a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), 0.5, 1.0E-12, "zsygst upper type1 a10 imag");
        ASSERT_EQ_DBL(creal(a[2]), 1.0, 1.0E-12, "zsygst upper type1 a20 real");
        ASSERT_EQ_DBL(cimag(a[2]), -1.0, 1.0E-12, "zsygst upper type1 a20 imag");
        ASSERT_EQ_DBL(creal(a[5]), 1.0 / 3.0, 1.0E-12, "zsygst upper type1 a21 real");
        ASSERT_EQ_DBL(cimag(a[5]), -1.0 / 3.0, 1.0E-12, "zsygst upper type1 a21 imag");
    }

    TEST_CASE("Lower type 2 multiplies complex symmetric matrix");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        double _Complex a[9] = {make_cd(2.0, 0.0),  make_cd(1.0, -1.0), make_cd(3.0, 3.0),
                                make_cd(1.0, -1.0), make_cd(8.0, 0.0),  make_cd(2.0, 2.0),
                                make_cd(3.0, 3.0),  make_cd(2.0, 2.0),  make_cd(18.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, 0.0)};
        int ldb = 3;
        int info = -1;

        zsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zsygst lower type2 info");
        ASSERT_EQ_DBL(creal(a[1]), 2.0, 1.0E-12, "zsygst lower type2 a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), -2.0, 1.0E-12, "zsygst lower type2 a10 imag");
        ASSERT_EQ_DBL(creal(a[2]), 9.0, 1.0E-12, "zsygst lower type2 a20 real");
        ASSERT_EQ_DBL(cimag(a[2]), 9.0, 1.0E-12, "zsygst lower type2 a20 imag");
        ASSERT_EQ_DBL(creal(a[5]), 12.0, 1.0E-12, "zsygst lower type2 a21 real");
        ASSERT_EQ_DBL(cimag(a[5]), 12.0, 1.0E-12, "zsygst lower type2 a21 imag");
    }

    TEST_CASE("Upper type 3 uses distinct branch");
    {
        int itype = 3;
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {make_cd(2.0, 0.0),  make_cd(1.0, 1.0),  make_cd(3.0, -3.0),
                                make_cd(1.0, 1.0),  make_cd(8.0, 0.0),  make_cd(2.0, -2.0),
                                make_cd(3.0, -3.0), make_cd(2.0, -2.0), make_cd(18.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, 0.0)};
        int ldb = 3;
        int info = -1;

        zsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zsygst upper type3 info");
        ASSERT_EQ_DBL(creal(a[3]), 2.0, 1.0E-12, "zsygst upper type3 a01 real");
        ASSERT_EQ_DBL(cimag(a[3]), 2.0, 1.0E-12, "zsygst upper type3 a01 imag");
    }
}

int main(void) {
    srand(42);
    test_zsygst_basic();
    print_test_summary("zsygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
