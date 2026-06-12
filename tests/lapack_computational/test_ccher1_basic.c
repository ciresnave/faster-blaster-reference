/* Deterministic tests for ccher1_. */
#include "../test_common.h"

extern void ccher1_(char *uplo, int *n, float *alpha, float _Complex *x, int *incx, float _Complex *a, int *lda);

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_ccher1_basic(void) {
    TEST_SUITE("ccher1_ basic");

    TEST_CASE("n=0 is a no-op");
    {
        char uplo = 'U';
        int n = 0;
        float alpha = 2.0F;
        int incx = 1;
        int lda = 1;
        float _Complex x[1] = {make_cf(1.0F, 1.0F)};
        float _Complex a[1] = {make_cf(3.0F, 4.0F)};

        ccher1_(&uplo, &n, &alpha, x, &incx, a, &lda);

        ASSERT_EQ_FLT(__real__ a[0], 3.0F, 1.0E-6F, "ccher1 leaves matrix real part unchanged when n=0");
        ASSERT_EQ_FLT(__imag__ a[0], 4.0F, 1.0E-6F, "ccher1 leaves matrix imaginary part unchanged when n=0");
    }

    TEST_CASE("alpha=0 is a no-op");
    {
        char uplo = 'U';
        int n = 1;
        float alpha = 0.0F;
        int incx = 1;
        int lda = 1;
        float _Complex x[1] = {make_cf(1.0F, -1.0F)};
        float _Complex a[1] = {make_cf(2.0F, 0.5F)};

        ccher1_(&uplo, &n, &alpha, x, &incx, a, &lda);

        ASSERT_EQ_FLT(__real__ a[0], 2.0F, 1.0E-6F, "ccher1 leaves matrix real part unchanged when alpha=0");
        ASSERT_EQ_FLT(__imag__ a[0], 0.5F, 1.0E-6F, "ccher1 leaves matrix imaginary part unchanged when alpha=0");
    }

    TEST_CASE("2x2 upper-triangular Hermitian update");
    {
        char uplo = 'U';
        int n = 2;
        float alpha = 2.0F;
        int incx = 1;
        int lda = 2;
        float _Complex x[2] = {make_cf(1.0F, 1.0F), make_cf(2.0F, -1.0F)};
        float _Complex a[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        ccher1_(&uplo, &n, &alpha, x, &incx, a, &lda);

        ASSERT_EQ_FLT(__real__ a[0], 4.0F, 1.0E-5F, "ccher1 updates A(0,0) real part");
        ASSERT_EQ_FLT(__imag__ a[0], 0.0F, 1.0E-5F, "ccher1 keeps A(0,0) imaginary part zero");
        ASSERT_EQ_FLT(__real__ a[2], 2.0F, 1.0E-5F, "ccher1 updates A(0,1) real part");
        ASSERT_EQ_FLT(__imag__ a[2], 6.0F, 1.0E-5F, "ccher1 updates A(0,1) imaginary part");
        ASSERT_EQ_FLT(__real__ a[3], 10.0F, 1.0E-5F, "ccher1 updates A(1,1) real part");
        ASSERT_EQ_FLT(__imag__ a[3], 0.0F, 1.0E-5F, "ccher1 keeps A(1,1) imaginary part zero");
        ASSERT_EQ_FLT(__real__ a[1], 0.0F, 1.0E-6F, "ccher1 does not touch unstored lower entry real part");
        ASSERT_EQ_FLT(__imag__ a[1], 0.0F, 1.0E-6F, "ccher1 does not touch unstored lower entry imaginary part");
    }
}

int main(void) {
    test_ccher1_basic();
    print_test_summary("ccher1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
