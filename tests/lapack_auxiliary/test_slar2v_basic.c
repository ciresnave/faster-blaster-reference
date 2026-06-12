/* Deterministic tests for slar2v_. */
#include "../test_common.h"

extern void slar2v_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);

static void test_slar2v_basic(void) {
    TEST_SUITE("slar2v_ basic");

    TEST_CASE("applies independent rotations with unit strides");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float x[2] = {1.0F, 2.0F};
        float y[2] = {3.0F, 4.0F};
        float c[2] = {0.0F, -1.0F};
        float s[2] = {1.0F, 2.0F};

        slar2v_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(x[0], 3.0F, 1.0e-6F, "slar2v_ updates x[0] from old x and y");
        ASSERT_EQ_FLT(y[0], -1.0F, 1.0e-6F, "slar2v_ updates y[0] from old x and y");
        ASSERT_EQ_FLT(x[1], 6.0F, 1.0e-6F, "slar2v_ updates x[1] independently");
        ASSERT_EQ_FLT(y[1], -8.0F, 1.0e-6F, "slar2v_ updates y[1] independently");
    }

    TEST_CASE("honors non-unit vector and cosine strides");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int incc = 2;
        float x[4] = {1.0F, 99.0F, 2.0F, 88.0F};
        float y[4] = {3.0F, 77.0F, 4.0F, 66.0F};
        float c[4] = {2.0F, 55.0F, 0.0F, 44.0F};
        float s[4] = {0.0F, 33.0F, -1.0F, 22.0F};

        slar2v_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-6F, "slar2v_ strided x[0]");
        ASSERT_EQ_FLT(y[0], 6.0F, 1.0e-6F, "slar2v_ strided y[0]");
        ASSERT_EQ_FLT(x[2], -4.0F, 1.0e-6F, "slar2v_ strided x[2]");
        ASSERT_EQ_FLT(y[2], 2.0F, 1.0e-6F, "slar2v_ strided y[2]");
        ASSERT_EQ_FLT(x[1], 99.0F, 0.0F, "slar2v_ leaves skipped x entries untouched");
        ASSERT_EQ_FLT(y[1], 77.0F, 0.0F, "slar2v_ leaves skipped y entries untouched");
        ASSERT_EQ_FLT(c[1], 55.0F, 0.0F, "slar2v_ leaves skipped c entries untouched");
        ASSERT_EQ_FLT(s[1], 33.0F, 0.0F, "slar2v_ leaves skipped s entries untouched");
    }

    TEST_CASE("zero length quick return preserves buffers");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float x[1] = {9.0F};
        float y[1] = {8.0F};
        float c[1] = {7.0F};
        float s[1] = {6.0F};

        slar2v_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(x[0], 9.0F, 0.0F, "slar2v_ zero length preserves x");
        ASSERT_EQ_FLT(y[0], 8.0F, 0.0F, "slar2v_ zero length preserves y");
        ASSERT_EQ_FLT(c[0], 7.0F, 0.0F, "slar2v_ zero length preserves c");
        ASSERT_EQ_FLT(s[0], 6.0F, 0.0F, "slar2v_ zero length preserves s");
    }
}

int main(void) {
    srand(42);
    test_slar2v_basic();
    print_test_summary("slar2v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
