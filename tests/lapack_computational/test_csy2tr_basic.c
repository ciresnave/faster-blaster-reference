/* Deterministic tests for csy2tr_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_csy2tr_basic(void) {
    TEST_SUITE("csy2tr_ basic");

    TEST_CASE("Rejects invalid triangle selector");
    {
        char uplo = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = 0;
        float _Complex a[4] = {0};
        float _Complex b[4] = {0};

        csy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "csy2tr_ rejects invalid triangle selector");
    }

    TEST_CASE("Copies upper triangle into triangular storage");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float _Complex a[4] = {make_cf(1.0F, 1.0F), make_cf(2.0F, 2.0F), make_cf(3.0F, 3.0F), make_cf(4.0F, 4.0F)};
        float _Complex b[4] = {make_cf(-1.0F, 0.0F), make_cf(-1.0F, 0.0F), make_cf(-1.0F, 0.0F), make_cf(-1.0F, 0.0F)};

        csy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "csy2tr_ accepts upper-triangle copy");
        ASSERT_EQ_FLT(crealf(b[0]), 1.0F, 1.0E-6F, "csy2tr_ copies upper (0,0) real part");
        ASSERT_EQ_FLT(cimagf(b[0]), 1.0F, 1.0E-6F, "csy2tr_ copies upper (0,0) imaginary part");
        ASSERT_EQ_FLT(crealf(b[2]), 3.0F, 1.0E-6F, "csy2tr_ copies upper (0,1) real part");
        ASSERT_EQ_FLT(cimagf(b[2]), 3.0F, 1.0E-6F, "csy2tr_ copies upper (0,1) imaginary part");
        ASSERT_EQ_FLT(crealf(b[3]), 4.0F, 1.0E-6F, "csy2tr_ copies upper (1,1) real part");
        ASSERT_EQ_FLT(cimagf(b[3]), 4.0F, 1.0E-6F, "csy2tr_ copies upper (1,1) imaginary part");
        ASSERT_EQ_FLT(crealf(b[1]), -1.0F, 1.0E-6F, "csy2tr_ leaves lower entry untouched for upper copy");
    }

    TEST_CASE("Copies lower triangle into triangular storage");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float _Complex a[4] = {make_cf(1.0F, -1.0F), make_cf(2.0F, -2.0F), make_cf(3.0F, -3.0F), make_cf(4.0F, -4.0F)};
        float _Complex b[4] = {make_cf(-1.0F, 0.0F), make_cf(-1.0F, 0.0F), make_cf(-1.0F, 0.0F), make_cf(-1.0F, 0.0F)};

        csy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "csy2tr_ accepts lower-triangle copy");
        ASSERT_EQ_FLT(crealf(b[0]), 1.0F, 1.0E-6F, "csy2tr_ copies lower (0,0) real part");
        ASSERT_EQ_FLT(cimagf(b[0]), -1.0F, 1.0E-6F, "csy2tr_ copies lower (0,0) imaginary part");
        ASSERT_EQ_FLT(crealf(b[1]), 2.0F, 1.0E-6F, "csy2tr_ copies lower (1,0) real part");
        ASSERT_EQ_FLT(cimagf(b[1]), -2.0F, 1.0E-6F, "csy2tr_ copies lower (1,0) imaginary part");
        ASSERT_EQ_FLT(crealf(b[3]), 4.0F, 1.0E-6F, "csy2tr_ copies lower (1,1) real part");
        ASSERT_EQ_FLT(cimagf(b[3]), -4.0F, 1.0E-6F, "csy2tr_ copies lower (1,1) imaginary part");
        ASSERT_EQ_FLT(crealf(b[2]), -1.0F, 1.0E-6F, "csy2tr_ leaves upper entry untouched for lower copy");
    }
}

int main(void) {
    test_csy2tr_basic();
    print_test_summary("csy2tr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
