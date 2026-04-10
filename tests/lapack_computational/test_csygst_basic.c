#include "../test_common.h"

extern void csygst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_csygst_basic(void) {
    TEST_SUITE("csygst_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(1.0F, 1.0F), make_cf(3.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F)};
        int ldb = 2;
        int info = 0;

        csygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "csygst invalid itype");
    }

    TEST_CASE("Upper type 1 reduces complex symmetric matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F),  make_cf(1.0F, 1.0F),  make_cf(3.0F, -3.0F),
                               make_cf(1.0F, 1.0F),  make_cf(8.0F, 0.0F),  make_cf(2.0F, -2.0F),
                               make_cf(3.0F, -3.0F), make_cf(2.0F, -2.0F), make_cf(18.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 3;
        int info = -1;

        csygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "csygst upper type1 info");
        ASSERT_EQ_FLT(crealf(a[1]), 0.5F, 1.0E-6F, "csygst upper type1 a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.5F, 1.0E-6F, "csygst upper type1 a10 imag");
        ASSERT_EQ_FLT(crealf(a[2]), 1.0F, 1.0E-6F, "csygst upper type1 a20 real");
        ASSERT_EQ_FLT(cimagf(a[2]), -1.0F, 1.0E-6F, "csygst upper type1 a20 imag");
        ASSERT_EQ_FLT(crealf(a[5]), 1.0F / 3.0F, 1.0E-6F, "csygst upper type1 a21 real");
        ASSERT_EQ_FLT(cimagf(a[5]), -1.0F / 3.0F, 1.0E-6F, "csygst upper type1 a21 imag");
    }

    TEST_CASE("Lower type 2 multiplies complex symmetric matrix");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F),  make_cf(1.0F, -1.0F), make_cf(3.0F, 3.0F),
                               make_cf(1.0F, -1.0F), make_cf(8.0F, 0.0F),  make_cf(2.0F, 2.0F),
                               make_cf(3.0F, 3.0F),  make_cf(2.0F, 2.0F),  make_cf(18.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 3;
        int info = -1;

        csygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "csygst lower type2 info");
        ASSERT_EQ_FLT(crealf(a[1]), 2.0F, 1.0E-6F, "csygst lower type2 a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), -2.0F, 1.0E-6F, "csygst lower type2 a10 imag");
        ASSERT_EQ_FLT(crealf(a[2]), 9.0F, 1.0E-6F, "csygst lower type2 a20 real");
        ASSERT_EQ_FLT(cimagf(a[2]), 9.0F, 1.0E-6F, "csygst lower type2 a20 imag");
        ASSERT_EQ_FLT(crealf(a[5]), 12.0F, 1.0E-6F, "csygst lower type2 a21 real");
        ASSERT_EQ_FLT(cimagf(a[5]), 12.0F, 1.0E-6F, "csygst lower type2 a21 imag");
    }

    TEST_CASE("Upper type 3 uses distinct branch");
    {
        int itype = 3;
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F),  make_cf(1.0F, 1.0F),  make_cf(3.0F, -3.0F),
                               make_cf(1.0F, 1.0F),  make_cf(8.0F, 0.0F),  make_cf(2.0F, -2.0F),
                               make_cf(3.0F, -3.0F), make_cf(2.0F, -2.0F), make_cf(18.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 3;
        int info = -1;

        csygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "csygst upper type3 info");
        ASSERT_EQ_FLT(crealf(a[3]), 2.0F, 1.0E-6F, "csygst upper type3 a01 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 2.0F, 1.0E-6F, "csygst upper type3 a01 imag");
    }
}

int main(void) {
    srand(42);
    test_csygst_basic();
    print_test_summary("csygst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
