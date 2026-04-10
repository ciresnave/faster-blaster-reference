/* Deterministic tests for dgbmvx_ */
#include "../test_common.h"

extern void dgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                    int *incx, double *beta, double *y, int *incy);

static void test_dgbmvx_basic(void) {
    TEST_SUITE("dgbmvx_ basic");
    TEST_CASE("No-trans applies banded multiply with beta scaling");
    {
        char trans = 'N';
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        double alpha = 2.0;
        double beta = 0.5;
        double ab[9] = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 0.0};
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {10.0, 20.0, 30.0};

        dgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 19.0, 1.0e-12, "dgbmvx row0");
        ASSERT_EQ_DBL(y[1], 66.0, 1.0e-12, "dgbmvx row1");
        ASSERT_EQ_DBL(y[2], 77.0, 1.0e-12, "dgbmvx row2");
    }
    TEST_CASE("Conjugate code is accepted as transpose for real inputs");
    {
        char trans = 'C';
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = -1;
        int incy = -1;
        double alpha = 1.0;
        double beta = 0.5;
        double ab[4] = {1.0, 2.0, 3.0, 4.0};
        double x[3] = {5.0, -1.0, 2.0};
        double y[2] = {10.0, 20.0};

        dgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 22.0, 1.0e-12, "dgbmvx stored y0");
        ASSERT_EQ_DBL(y[1], 10.0, 1.0e-12, "dgbmvx stored y1");
    }
    TEST_CASE("Quick return leaves y unchanged when alpha is zero and beta is one");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int incx = 1;
        int incy = 1;
        double alpha = 0.0;
        double beta = 1.0;
        double ab[2] = {4.0, 5.0};
        double x[2] = {7.0, 8.0};
        double y[2] = {-3.0, 9.0};

        dgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], -3.0, 1.0e-12, "dgbmvx quick return y0");
        ASSERT_EQ_DBL(y[1], 9.0, 1.0e-12, "dgbmvx quick return y1");
    }
}

int main(void) {
    srand(42);
    test_dgbmvx_basic();
    print_test_summary("dgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
