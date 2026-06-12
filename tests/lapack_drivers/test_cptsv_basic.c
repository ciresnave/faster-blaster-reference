
/* Deterministic tests for cptsv_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value;

    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_cptsv_basic(void) {
    TEST_SUITE("cptsv_ basic");

    TEST_CASE("Solves a 2x2 complex Hermitian positive definite tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_complex_float(1.0F, 1.0F)};
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };

        cptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cptsv_ returns success");
        ASSERT_EQ_FLT(__real__(b[0]), 1.0F, 1.0e-5F, "cptsv_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__(b[0]), 1.0F, 1.0e-5F, "cptsv_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__(b[1]), 2.0F, 1.0e-5F, "cptsv_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__(b[1]), -1.0F, 1.0e-5F, "cptsv_ solves x[1].imag");
    }

    TEST_CASE("Reports the first non-positive pivot in a non-HPD system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float d[2] = {1.0F, 1.0F};
        float _Complex e[1] = {make_complex_float(2.0F, 0.0F)};
        float _Complex b[2] = {
            make_complex_float(7.0F, -2.0F),
            make_complex_float(3.0F, 1.0F),
        };

        cptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "cptsv_ reports the failing second pivot");
        ASSERT_EQ_FLT(__real__(b[0]), 7.0F, 0.0F, "cptsv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__(b[0]), -2.0F, 0.0F, "cptsv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_FLT(__real__(b[1]), 3.0F, 0.0F, "cptsv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__(b[1]), 1.0F, 0.0F, "cptsv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Quick-returns when there are no equations");
    {
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        float d[1] = {9.0F};
        float _Complex e[1] = {make_complex_float(8.0F, 0.0F)};
        float _Complex b[1] = {make_complex_float(123.0F, -4.0F)};

        cptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cptsv_ quick-return succeeds");
        ASSERT_EQ_FLT(__real__(b[0]), 123.0F, 0.0F, "cptsv_ leaves B.real unchanged on quick return");
        ASSERT_EQ_FLT(__imag__(b[0]), -4.0F, 0.0F, "cptsv_ leaves B.imag unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_cptsv_basic();
    print_test_summary("cptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
