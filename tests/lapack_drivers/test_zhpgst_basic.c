#include "../test_common.h"

extern void zhpgst_(int *itype, char *uplo, int *n, double _Complex *ap, double _Complex *bp, int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhpgst_basic(void) {
    TEST_SUITE("zhpgst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {make_cd(2.0, 0.0), make_cd(1.0, 1.0), make_cd(8.0, 0.0)};
        double _Complex bp[3] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        int info = 0;

        zhpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -1, "zhpgst invalid itype");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        double _Complex ap[3] = {make_cd(2.0, 0.0), make_cd(1.0, 1.0), make_cd(8.0, 0.0)};
        double _Complex bp[3] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        int info = 0;

        zhpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -2, "zhpgst invalid uplo");
    }

    TEST_CASE("Upper packed type 1 reduces Hermitian matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {make_cd(2.0, 0.0),  make_cd(1.0, 1.0),  make_cd(8.0, 0.0),
                                 make_cd(3.0, -3.0), make_cd(2.0, -2.0), make_cd(18.0, 0.0)};
        double _Complex bp[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, 0.0)};
        int info = -1;

        zhpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "zhpgst upper type1 info");
        ASSERT_EQ_DBL(creal(ap[0]), 2.0, 1.0E-12, "zhpgst upper type1 diag 0 real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0E-12, "zhpgst upper type1 diag 0 imag");
        ASSERT_EQ_DBL(creal(ap[1]), 0.5, 1.0E-12, "zhpgst upper type1 offdiag 01 real");
        ASSERT_EQ_DBL(cimag(ap[1]), 0.5, 1.0E-12, "zhpgst upper type1 offdiag 01 imag");
        ASSERT_EQ_DBL(creal(ap[2]), 2.0, 1.0E-12, "zhpgst upper type1 diag 1 real");
        ASSERT_EQ_DBL(creal(ap[3]), 1.0, 1.0E-12, "zhpgst upper type1 offdiag 02 real");
        ASSERT_EQ_DBL(cimag(ap[3]), -1.0, 1.0E-12, "zhpgst upper type1 offdiag 02 imag");
        ASSERT_EQ_DBL(creal(ap[4]), 1.0 / 3.0, 1.0E-12, "zhpgst upper type1 offdiag 12 real");
        ASSERT_EQ_DBL(cimag(ap[4]), -1.0 / 3.0, 1.0E-12, "zhpgst upper type1 offdiag 12 imag");
        ASSERT_EQ_DBL(creal(ap[5]), 2.0, 1.0E-12, "zhpgst upper type1 diag 2 real");
    }

    TEST_CASE("Lower packed type 2 multiplies Hermitian matrix");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(1.0, -1.0), make_cd(3.0, 3.0),
                                 make_cd(8.0, 0.0), make_cd(2.0, 2.0),  make_cd(18.0, 0.0)};
        double _Complex bp[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                 make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(3.0, 0.0)};
        int info = -1;

        zhpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "zhpgst lower type2 info");
        ASSERT_EQ_DBL(creal(ap[0]), 2.0, 1.0E-12, "zhpgst lower type2 diag 0 real");
        ASSERT_EQ_DBL(creal(ap[1]), 2.0, 1.0E-12, "zhpgst lower type2 offdiag 10 real");
        ASSERT_EQ_DBL(cimag(ap[1]), -2.0, 1.0E-12, "zhpgst lower type2 offdiag 10 imag");
        ASSERT_EQ_DBL(creal(ap[2]), 9.0, 1.0E-12, "zhpgst lower type2 offdiag 20 real");
        ASSERT_EQ_DBL(cimag(ap[2]), 9.0, 1.0E-12, "zhpgst lower type2 offdiag 20 imag");
        ASSERT_EQ_DBL(creal(ap[3]), 32.0, 1.0E-12, "zhpgst lower type2 diag 1 real");
        ASSERT_EQ_DBL(creal(ap[4]), 12.0, 1.0E-12, "zhpgst lower type2 offdiag 21 real");
        ASSERT_EQ_DBL(cimag(ap[4]), 12.0, 1.0E-12, "zhpgst lower type2 offdiag 21 imag");
        ASSERT_EQ_DBL(creal(ap[5]), 162.0, 1.0E-12, "zhpgst lower type2 diag 2 real");
    }
}

int main(void) {
    srand(42);
    test_zhpgst_basic();
    print_test_summary("zhpgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
