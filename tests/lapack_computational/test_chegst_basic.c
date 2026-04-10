#include "../test_common.h"

extern void chegst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    int *info);

static float _Complex make_hcf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chegst_basic(void) {
    TEST_SUITE("chegst_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        float _Complex a[4] = {make_hcf(2.0F, 0.0F), make_hcf(1.0F, -1.0F), make_hcf(1.0F, 1.0F), make_hcf(3.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_hcf(1.0F, 0.0F), make_hcf(0.0F, 0.0F), make_hcf(0.0F, 0.0F), make_hcf(2.0F, 0.0F)};
        int ldb = 2;
        int info = 0;

        chegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -2, "chegst invalid uplo");
    }

    TEST_CASE("Upper type 1 reduces Hermitian matrix");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_hcf(2.0F, 0.0F),  make_hcf(1.0F, -1.0F), make_hcf(3.0F, 3.0F),
                               make_hcf(1.0F, 1.0F),  make_hcf(8.0F, 0.0F),  make_hcf(2.0F, 2.0F),
                               make_hcf(3.0F, -3.0F), make_hcf(2.0F, -2.0F), make_hcf(18.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_hcf(1.0F, 0.0F), make_hcf(0.0F, 0.0F), make_hcf(0.0F, 0.0F),
                               make_hcf(0.0F, 0.0F), make_hcf(2.0F, 0.0F), make_hcf(0.0F, 0.0F),
                               make_hcf(0.0F, 0.0F), make_hcf(0.0F, 0.0F), make_hcf(3.0F, 0.0F)};
        int ldb = 3;
        int info = -1;

        chegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "chegst upper type1 info");
        ASSERT_EQ_FLT(crealf(a[1]), 0.5F, 1.0E-6F, "chegst upper type1 a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), -0.5F, 1.0E-6F, "chegst upper type1 a10 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 0.5F, 1.0E-6F, "chegst upper type1 a01 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.5F, 1.0E-6F, "chegst upper type1 a01 imag");
    }

    TEST_CASE("Lower type 2 multiplies Hermitian matrix");
    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        float _Complex a[9] = {make_hcf(2.0F, 0.0F),  make_hcf(1.0F, -1.0F), make_hcf(3.0F, 3.0F),
                               make_hcf(1.0F, 1.0F),  make_hcf(8.0F, 0.0F),  make_hcf(2.0F, 2.0F),
                               make_hcf(3.0F, -3.0F), make_hcf(2.0F, -2.0F), make_hcf(18.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_hcf(1.0F, 0.0F), make_hcf(0.0F, 0.0F), make_hcf(0.0F, 0.0F),
                               make_hcf(0.0F, 0.0F), make_hcf(2.0F, 0.0F), make_hcf(0.0F, 0.0F),
                               make_hcf(0.0F, 0.0F), make_hcf(0.0F, 0.0F), make_hcf(3.0F, 0.0F)};
        int ldb = 3;
        int info = -1;

        chegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "chegst lower type2 info");
        ASSERT_EQ_FLT(crealf(a[1]), 2.0F, 1.0E-6F, "chegst lower type2 a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), -2.0F, 1.0E-6F, "chegst lower type2 a10 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 2.0F, 1.0E-6F, "chegst lower type2 a01 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 2.0F, 1.0E-6F, "chegst lower type2 a01 imag");
    }
}

int main(void) {
    srand(42);
    test_chegst_basic();
    print_test_summary("chegst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
