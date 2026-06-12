
/* Deterministic tests for cppsv_. */
#include "../test_common.h"

extern void cppsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_cppsv_basic(void) {
    TEST_SUITE("cppsv_ basic");

    TEST_CASE("Solves a 2x2 upper-packed Hermitian positive definite system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(6.0F, -1.0F),
        };

        cppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cppsv_ returns success");
        ASSERT_EQ_FLT(crealf(b[0]), 1.0F, 1.0e-5F, "cppsv_ solves x[0].real");
        ASSERT_EQ_FLT(cimagf(b[0]), 1.0F, 1.0e-5F, "cppsv_ solves x[0].imag");
        ASSERT_EQ_FLT(crealf(b[1]), 2.0F, 1.0e-5F, "cppsv_ solves x[1].real");
        ASSERT_EQ_FLT(cimagf(b[1]), -1.0F, 1.0e-5F, "cppsv_ solves x[1].imag");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-HPD packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float _Complex ap[3] = {
            make_complex_float(1.0F, 0.0F),
            make_complex_float(2.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(7.0F, -2.0F),
            make_complex_float(3.0F, 1.0F),
        };

        cppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "cppsv_ reports the failing second pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 7.0F, 0.0F, "cppsv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_FLT(cimagf(b[0]), -2.0F, 0.0F, "cppsv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_FLT(crealf(b[1]), 3.0F, 0.0F, "cppsv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_FLT(cimagf(b[1]), 1.0F, 0.0F, "cppsv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects an invalid triangle selector");
    {
        char uplo = 'X';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = 0;
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };

        cppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, -1, "cppsv_ reports an invalid UPLO value");
        ASSERT_EQ_FLT(crealf(b[0]), 123.0F, 0.0F, "cppsv_ leaves B[0].real unchanged on validation failure");
        ASSERT_EQ_FLT(cimagf(b[0]), -7.0F, 0.0F, "cppsv_ leaves B[0].imag unchanged on validation failure");
        ASSERT_EQ_FLT(crealf(b[1]), 5.0F, 0.0F, "cppsv_ leaves B[1].real unchanged on validation failure");
        ASSERT_EQ_FLT(cimagf(b[1]), 6.0F, 0.0F, "cppsv_ leaves B[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_cppsv_basic();
    print_test_summary("cppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
