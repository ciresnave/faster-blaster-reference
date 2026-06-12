/* Deterministic tests for zgtsv_. */
#include "../test_common.h"

typedef struct {
    double r;
    double i;
} lapack_complex_double;

extern void zgtsv_(int *n, int *nrhs, lapack_complex_double *dl, lapack_complex_double *d, lapack_complex_double *du,
                   lapack_complex_double *b, int *ldb, int *info);

static void test_zgtsv_basic(void) {
    TEST_SUITE("zgtsv_ basic");

    TEST_CASE("Solves a 2x2 complex tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        lapack_complex_double dl[1] = {{1.0, 0.0}};
        lapack_complex_double d[2] = {{4.0, 0.0}, {3.0, 0.0}};
        lapack_complex_double du[1] = {{1.0, 0.0}};
        lapack_complex_double b[2] = {{5.0, 0.0}, {4.0, 0.0}};

        zgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zgtsv_ returns success");
        ASSERT_EQ_DBL(b[0].r, 1.0, 1.0e-12, "zgtsv_ computes x[0].real");
        ASSERT_EQ_DBL(b[0].i, 0.0, 1.0e-12, "zgtsv_ computes x[0].imag");
        ASSERT_EQ_DBL(b[1].r, 1.0, 1.0e-12, "zgtsv_ computes x[1].real");
        ASSERT_EQ_DBL(b[1].i, 0.0, 1.0e-12, "zgtsv_ computes x[1].imag");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        lapack_complex_double dl[1] = {{1.0, 0.0}};
        lapack_complex_double d[2] = {{4.0, 0.0}, {3.0, 0.0}};
        lapack_complex_double du[1] = {{1.0, 0.0}};
        lapack_complex_double b[2] = {{5.0, 0.0}, {4.0, 0.0}};

        zgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "zgtsv_ reports an invalid leading dimension");
        ASSERT_EQ_DBL(b[0].r, 5.0, 0.0, "zgtsv_ leaves the first RHS real entry unchanged on error");
        ASSERT_EQ_DBL(b[0].i, 0.0, 0.0, "zgtsv_ leaves the first RHS imaginary entry unchanged on error");
        ASSERT_EQ_DBL(b[1].r, 4.0, 0.0, "zgtsv_ leaves the second RHS real entry unchanged on error");
        ASSERT_EQ_DBL(b[1].i, 0.0, 0.0, "zgtsv_ leaves the second RHS imaginary entry unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zgtsv_basic();
    print_test_summary("zgtsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
