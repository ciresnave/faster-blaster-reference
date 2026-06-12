/* Deterministic tests for dlar2v_. */
#include "../test_common.h"

extern void dlar2v_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);

static void test_dlar2v_basic(void) {
    TEST_SUITE("dlar2v_ basic");

    TEST_CASE("applies independent rotations with unit strides");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double x[2] = {1.0, 2.0};
        double y[2] = {3.0, 4.0};
        double c[2] = {0.0, -1.0};
        double s[2] = {1.0, 2.0};

        dlar2v_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(x[0], 3.0, 1.0e-12, "dlar2v_ updates x[0] from old x and y");
        ASSERT_EQ_DBL(y[0], -1.0, 1.0e-12, "dlar2v_ updates y[0] from old x and y");
        ASSERT_EQ_DBL(x[1], 6.0, 1.0e-12, "dlar2v_ updates x[1] independently");
        ASSERT_EQ_DBL(y[1], -8.0, 1.0e-12, "dlar2v_ updates y[1] independently");
    }

    TEST_CASE("honors non-unit vector and cosine strides");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int incc = 2;
        double x[4] = {1.0, 99.0, 2.0, 88.0};
        double y[4] = {3.0, 77.0, 4.0, 66.0};
        double c[4] = {2.0, 55.0, 0.0, 44.0};
        double s[4] = {0.0, 33.0, -1.0, 22.0};

        dlar2v_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dlar2v_ strided x[0]");
        ASSERT_EQ_DBL(y[0], 6.0, 1.0e-12, "dlar2v_ strided y[0]");
        ASSERT_EQ_DBL(x[2], -4.0, 1.0e-12, "dlar2v_ strided x[2]");
        ASSERT_EQ_DBL(y[2], 2.0, 1.0e-12, "dlar2v_ strided y[2]");
        ASSERT_EQ_DBL(x[1], 99.0, 0.0, "dlar2v_ leaves skipped x entries untouched");
        ASSERT_EQ_DBL(y[1], 77.0, 0.0, "dlar2v_ leaves skipped y entries untouched");
        ASSERT_EQ_DBL(c[1], 55.0, 0.0, "dlar2v_ leaves skipped c entries untouched");
        ASSERT_EQ_DBL(s[1], 33.0, 0.0, "dlar2v_ leaves skipped s entries untouched");
    }

    TEST_CASE("zero length quick return preserves buffers");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double x[1] = {9.0};
        double y[1] = {8.0};
        double c[1] = {7.0};
        double s[1] = {6.0};

        dlar2v_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(x[0], 9.0, 0.0, "dlar2v_ zero length preserves x");
        ASSERT_EQ_DBL(y[0], 8.0, 0.0, "dlar2v_ zero length preserves y");
        ASSERT_EQ_DBL(c[0], 7.0, 0.0, "dlar2v_ zero length preserves c");
        ASSERT_EQ_DBL(s[0], 6.0, 0.0, "dlar2v_ zero length preserves s");
    }
}

int main(void) {
    srand(42);
    test_dlar2v_basic();
    print_test_summary("dlar2v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
