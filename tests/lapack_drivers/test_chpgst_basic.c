#include "../test_common.h"

extern void chpgst_(int *itype, char *uplo, int *n, float _Complex *ap, float _Complex *bp, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chpgst_basic(void) {
    TEST_SUITE("chpgst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(8.0F, 0.0F)};
        float _Complex bp[3] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int info = 0;

        chpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -1, "chpgst invalid itype");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(8.0F, 0.0F)};
        float _Complex bp[3] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int info = 0;

        chpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, -2, "chpgst invalid uplo");
    }

    TEST_CASE("Upper packed type 1 reduces Hermitian matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {make_cf(2.0F, 0.0F),  make_cf(1.0F, 1.0F),  make_cf(8.0F, 0.0F),
                                make_cf(3.0F, -3.0F), make_cf(2.0F, -2.0F), make_cf(18.0F, 0.0F)};
        float _Complex bp[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int info = -1;

        chpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "chpgst upper type1 info");
        ASSERT_EQ_FLT(crealf(ap[0]), 2.0F, 1.0E-6F, "chpgst upper type1 diag 0 real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0E-6F, "chpgst upper type1 diag 0 imag");
        ASSERT_EQ_FLT(crealf(ap[1]), 0.5F, 1.0E-6F, "chpgst upper type1 offdiag 01 real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 0.5F, 1.0E-6F, "chpgst upper type1 offdiag 01 imag");
        ASSERT_EQ_FLT(crealf(ap[2]), 2.0F, 1.0E-6F, "chpgst upper type1 diag 1 real");
        ASSERT_EQ_FLT(crealf(ap[3]), 1.0F, 1.0E-6F, "chpgst upper type1 offdiag 02 real");
        ASSERT_EQ_FLT(cimagf(ap[3]), -1.0F, 1.0E-6F, "chpgst upper type1 offdiag 02 imag");
        ASSERT_EQ_FLT(crealf(ap[4]), 1.0F / 3.0F, 1.0E-6F, "chpgst upper type1 offdiag 12 real");
        ASSERT_EQ_FLT(cimagf(ap[4]), -1.0F / 3.0F, 1.0E-6F, "chpgst upper type1 offdiag 12 imag");
        ASSERT_EQ_FLT(crealf(ap[5]), 2.0F, 1.0E-6F, "chpgst upper type1 diag 2 real");
    }

    TEST_CASE("Lower packed type 2 multiplies Hermitian matrix");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(1.0F, -1.0F), make_cf(3.0F, 3.0F),
                                make_cf(8.0F, 0.0F), make_cf(2.0F, 2.0F),  make_cf(18.0F, 0.0F)};
        float _Complex bp[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int info = -1;

        chpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(info, 0, "chpgst lower type2 info");
        ASSERT_EQ_FLT(crealf(ap[0]), 2.0F, 1.0E-6F, "chpgst lower type2 diag 0 real");
        ASSERT_EQ_FLT(crealf(ap[1]), 2.0F, 1.0E-6F, "chpgst lower type2 offdiag 10 real");
        ASSERT_EQ_FLT(cimagf(ap[1]), -2.0F, 1.0E-6F, "chpgst lower type2 offdiag 10 imag");
        ASSERT_EQ_FLT(crealf(ap[2]), 9.0F, 1.0E-6F, "chpgst lower type2 offdiag 20 real");
        ASSERT_EQ_FLT(cimagf(ap[2]), 9.0F, 1.0E-6F, "chpgst lower type2 offdiag 20 imag");
        ASSERT_EQ_FLT(crealf(ap[3]), 32.0F, 1.0E-6F, "chpgst lower type2 diag 1 real");
        ASSERT_EQ_FLT(crealf(ap[4]), 12.0F, 1.0E-6F, "chpgst lower type2 offdiag 21 real");
        ASSERT_EQ_FLT(cimagf(ap[4]), 12.0F, 1.0E-6F, "chpgst lower type2 offdiag 21 imag");
        ASSERT_EQ_FLT(crealf(ap[5]), 162.0F, 1.0E-6F, "chpgst lower type2 diag 2 real");
    }
}

int main(void) {
    srand(42);
    test_chpgst_basic();
    print_test_summary("chpgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
