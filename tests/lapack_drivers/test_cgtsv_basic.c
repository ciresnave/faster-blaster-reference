
/* Deterministic tests for cgtsv_. */
#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_complex_float;

extern void cgtsv_(int *n, int *nrhs, lapack_complex_float *dl, lapack_complex_float *d, lapack_complex_float *du,
                   lapack_complex_float *b, int *ldb, int *info);

static void test_cgtsv_basic(void) {
    TEST_SUITE("cgtsv_ basic");

    TEST_CASE("Solves a 2x2 complex tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        lapack_complex_float dl[1] = {{1.0F, 0.0F}};
        lapack_complex_float d[2] = {{4.0F, 0.0F}, {3.0F, 0.0F}};
        lapack_complex_float du[1] = {{1.0F, 0.0F}};
        lapack_complex_float b[2] = {{5.0F, 0.0F}, {4.0F, 0.0F}};

        cgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cgtsv_ returns success");
        ASSERT_EQ_FLT(b[0].r, 1.0F, 1.0e-5F, "cgtsv_ computes x[0].real");
        ASSERT_EQ_FLT(b[0].i, 0.0F, 1.0e-5F, "cgtsv_ computes x[0].imag");
        ASSERT_EQ_FLT(b[1].r, 1.0F, 1.0e-5F, "cgtsv_ computes x[1].real");
        ASSERT_EQ_FLT(b[1].i, 0.0F, 1.0e-5F, "cgtsv_ computes x[1].imag");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        lapack_complex_float dl[1] = {{1.0F, 0.0F}};
        lapack_complex_float d[2] = {{4.0F, 0.0F}, {3.0F, 0.0F}};
        lapack_complex_float du[1] = {{1.0F, 0.0F}};
        lapack_complex_float b[2] = {{5.0F, 0.0F}, {4.0F, 0.0F}};

        cgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "cgtsv_ reports an invalid leading dimension");
        ASSERT_EQ_FLT(b[0].r, 5.0F, 0.0F, "cgtsv_ leaves the first RHS real entry unchanged on error");
        ASSERT_EQ_FLT(b[0].i, 0.0F, 0.0F, "cgtsv_ leaves the first RHS imaginary entry unchanged on error");
        ASSERT_EQ_FLT(b[1].r, 4.0F, 0.0F, "cgtsv_ leaves the second RHS real entry unchanged on error");
        ASSERT_EQ_FLT(b[1].i, 0.0F, 0.0F, "cgtsv_ leaves the second RHS imaginary entry unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cgtsv_basic();
    print_test_summary("cgtsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
