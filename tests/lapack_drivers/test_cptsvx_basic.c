
/* Deterministic tests for cptsvx_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value;

    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_cptsvx_basic(void) {
    TEST_SUITE("cptsvx_ basic");

    TEST_CASE("Solves a 2x2 complex Hermitian positive definite tridiagonal system with a fresh factorization");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_complex_float(1.0F, 1.0F)};
        float df[2] = {0.0F, 0.0F};
        float _Complex ef[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };
        float _Complex x[2] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(0.0F, 0.0F),
        };
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cptsvx_ returns success");
        ASSERT_EQ_FLT(__real__(x[0]), 1.0F, 1.0e-5F, "cptsvx_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__(x[0]), 1.0F, 1.0e-5F, "cptsvx_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__(x[1]), 2.0F, 1.0e-5F, "cptsvx_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__(x[1]), -1.0F, 1.0e-5F, "cptsvx_ solves x[1].imag");
        ASSERT_TRUE(rcond > 0.0F, "cptsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "cptsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "cptsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "cptsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reuses a caller-supplied factorization");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_complex_float(1.0F, 1.0F)};
        float df[2] = {0.0F, 0.0F};
        float _Complex ef[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b1[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };
        float _Complex x1[2] = {0};
        float _Complex b2[2] = {
            make_complex_float(8.75F, -4.25F),
            make_complex_float(5.5F, 2.25F),
        };
        float _Complex x2[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cptsvx_(&fact, &n, &nrhs, d, e, df, ef, b1, &ldb, x1, &ldx, &rcond, ferr, berr, work, rwork, &info);

        fact = 'F';
        rcond = 0.0F;
        ferr[0] = 0.0F;
        berr[0] = 0.0F;
        cptsvx_(&fact, &n, &nrhs, d, e, df, ef, b2, &ldb, x2, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cptsvx_ accepts a precomputed factorization");
        ASSERT_EQ_FLT(__real__(x2[0]), 2.0F, 1.0e-5F, "cptsvx_ reuses the factorization for x[0].real");
        ASSERT_EQ_FLT(__imag__(x2[0]), -1.0F, 1.0e-5F, "cptsvx_ reuses the factorization for x[0].imag");
        ASSERT_EQ_FLT(__real__(x2[1]), 0.5F, 1.0e-5F, "cptsvx_ reuses the factorization for x[1].real");
        ASSERT_EQ_FLT(__imag__(x2[1]), 0.25F, 1.0e-5F, "cptsvx_ reuses the factorization for x[1].imag");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_complex_float(1.0F, 1.0F)};
        float df[2] = {0.0F, 0.0F};
        float _Complex ef[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };
        float _Complex x[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -9, "cptsvx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(__real__(x[0]), 123.0F, 0.0F, "cptsvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_FLT(__imag__(x[0]), -7.0F, 0.0F, "cptsvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_FLT(__real__(x[1]), 5.0F, 0.0F, "cptsvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_FLT(__imag__(x[1]), 6.0F, 0.0F, "cptsvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cptsvx_basic();
    print_test_summary("cptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
