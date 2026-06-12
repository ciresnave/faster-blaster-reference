
/* Deterministic tests for cposv_. */
#include "../test_common.h"

extern void cposv_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void fill_hpd_lower(float _Complex *a) {
    a[0] = make_complex_float(4.0F, 0.0F);
    a[1] = make_complex_float(1.0F, 1.0F);
    a[2] = make_complex_float(0.0F, 0.0F);
    a[3] = make_complex_float(5.0F, 0.0F);
}

static void test_cposv_basic(void) {
    TEST_SUITE("cposv_ basic");

    TEST_CASE("Solves a 2x2 Hermitian positive definite system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float _Complex a[4];
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };

        fill_hpd_lower(a);
        cposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cposv_ returns success");
        ASSERT_EQ_FLT(__real__ b[0], 1.0F, 1.0e-5F, "cposv_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__ b[0], 1.0F, 1.0e-5F, "cposv_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__ b[1], 2.0F, 1.0e-5F, "cposv_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__ b[1], -1.0F, 1.0e-5F, "cposv_ solves x[1].imag");
    }

    TEST_CASE("Reports a non-HPD matrix during Cholesky factorization");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float _Complex a[4] = {
            make_complex_float(1.0F, 0.0F),
            make_complex_float(2.0F, 0.0F),
            make_complex_float(0.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(7.0F, -2.0F),
            make_complex_float(3.0F, 1.0F),
        };

        cposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "cposv_ reports the failing second pivot");
        ASSERT_EQ_FLT(__real__ b[0], 7.0F, 0.0F, "cposv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__ b[0], -2.0F, 0.0F, "cposv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_FLT(__real__ b[1], 3.0F, 0.0F, "cposv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__ b[1], 1.0F, 0.0F, "cposv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Quick-returns when there are no equations");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = -1;
        float _Complex a[1] = {make_complex_float(9.0F, 0.0F)};
        float _Complex b[1] = {make_complex_float(123.0F, -4.0F)};

        cposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cposv_ quick-return succeeds");
        ASSERT_EQ_FLT(__real__ b[0], 123.0F, 0.0F, "cposv_ leaves B.real unchanged on quick return");
        ASSERT_EQ_FLT(__imag__ b[0], -4.0F, 0.0F, "cposv_ leaves B.imag unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_cposv_basic();
    print_test_summary("cposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
