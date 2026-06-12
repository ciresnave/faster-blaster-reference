/* Deterministic tests for cspsv_. */
#include "../test_common.h"

extern void cspsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                   int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_cspsv_basic(void) {
    TEST_SUITE("cspsv_ basic");

    TEST_CASE("Solves a 2x2 packed complex symmetric system through the lower-storage path");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(7.0F, 1.0F),
            make_complex_float(7.0F, -2.0F),
        };

        cspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cspsv_ returns success");
        ASSERT_EQ_INT(ipiv[0], 1, "cspsv_ keeps the first pivot in place");
        ASSERT_EQ_INT(ipiv[1], 2, "cspsv_ keeps the second pivot in place");
        ASSERT_EQ_FLT(__real__ b[0], 1.0F, 1.0e-5F, "cspsv_ solves b[0].real");
        ASSERT_EQ_FLT(__imag__ b[0], 0.0F, 1.0e-5F, "cspsv_ solves b[0].imag");
        ASSERT_EQ_FLT(__real__ b[1], 2.0F, 1.0e-5F, "cspsv_ solves b[1].real");
        ASSERT_EQ_FLT(__imag__ b[1], -1.0F, 1.0e-5F, "cspsv_ solves b[1].imag");
    }

    TEST_CASE("Reports a singular packed factorization failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex ap[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b[1] = {make_complex_float(7.0F, -2.0F)};

        cspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 1, "cspsv_ reports the failing first pivot");
        ASSERT_EQ_FLT(__real__ b[0], 7.0F, 0.0F, "cspsv_ leaves B.real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__ b[0], -2.0F, 0.0F, "cspsv_ leaves B.imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };

        cspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "cspsv_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(__real__ b[0], 123.0F, 0.0F, "cspsv_ leaves B[0].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ b[0], -7.0F, 0.0F, "cspsv_ leaves B[0].imag unchanged on error");
        ASSERT_EQ_FLT(__real__ b[1], 5.0F, 0.0F, "cspsv_ leaves B[1].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ b[1], 6.0F, 0.0F, "cspsv_ leaves B[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cspsv_basic();
    print_test_summary("cspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
