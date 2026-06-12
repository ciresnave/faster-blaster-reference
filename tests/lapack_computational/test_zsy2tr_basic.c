/* Deterministic tests for zsy2tr_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zsy2tr_basic(void) {
    TEST_SUITE("zsy2tr_ basic");

    TEST_CASE("Rejects invalid triangle selector");
    {
        char uplo = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = 0;
        double _Complex a[4] = {0};
        double _Complex b[4] = {0};

        zsy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "zsy2tr_ rejects invalid triangle selector");
    }

    TEST_CASE("Copies upper triangle into triangular storage");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        double _Complex a[4] = {make_cd(1.0, 1.0), make_cd(2.0, 2.0), make_cd(3.0, 3.0), make_cd(4.0, 4.0)};
        double _Complex b[4] = {make_cd(-1.0, 0.0), make_cd(-1.0, 0.0), make_cd(-1.0, 0.0), make_cd(-1.0, 0.0)};

        zsy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zsy2tr_ accepts upper-triangle copy");
        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1.0E-12, "zsy2tr_ copies upper (0,0) real part");
        ASSERT_EQ_DBL(cimag(b[0]), 1.0, 1.0E-12, "zsy2tr_ copies upper (0,0) imaginary part");
        ASSERT_EQ_DBL(creal(b[2]), 3.0, 1.0E-12, "zsy2tr_ copies upper (0,1) real part");
        ASSERT_EQ_DBL(cimag(b[2]), 3.0, 1.0E-12, "zsy2tr_ copies upper (0,1) imaginary part");
        ASSERT_EQ_DBL(creal(b[3]), 4.0, 1.0E-12, "zsy2tr_ copies upper (1,1) real part");
        ASSERT_EQ_DBL(cimag(b[3]), 4.0, 1.0E-12, "zsy2tr_ copies upper (1,1) imaginary part");
        ASSERT_EQ_DBL(creal(b[1]), -1.0, 1.0E-12, "zsy2tr_ leaves lower entry untouched for upper copy");
    }

    TEST_CASE("Copies lower triangle into triangular storage");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        double _Complex a[4] = {make_cd(1.0, -1.0), make_cd(2.0, -2.0), make_cd(3.0, -3.0), make_cd(4.0, -4.0)};
        double _Complex b[4] = {make_cd(-1.0, 0.0), make_cd(-1.0, 0.0), make_cd(-1.0, 0.0), make_cd(-1.0, 0.0)};

        zsy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zsy2tr_ accepts lower-triangle copy");
        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1.0E-12, "zsy2tr_ copies lower (0,0) real part");
        ASSERT_EQ_DBL(cimag(b[0]), -1.0, 1.0E-12, "zsy2tr_ copies lower (0,0) imaginary part");
        ASSERT_EQ_DBL(creal(b[1]), 2.0, 1.0E-12, "zsy2tr_ copies lower (1,0) real part");
        ASSERT_EQ_DBL(cimag(b[1]), -2.0, 1.0E-12, "zsy2tr_ copies lower (1,0) imaginary part");
        ASSERT_EQ_DBL(creal(b[3]), 4.0, 1.0E-12, "zsy2tr_ copies lower (1,1) real part");
        ASSERT_EQ_DBL(cimag(b[3]), -4.0, 1.0E-12, "zsy2tr_ copies lower (1,1) imaginary part");
        ASSERT_EQ_DBL(creal(b[2]), -1.0, 1.0E-12, "zsy2tr_ leaves upper entry untouched for lower copy");
    }
}

int main(void) {
    test_zsy2tr_basic();
    print_test_summary("zsy2tr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
