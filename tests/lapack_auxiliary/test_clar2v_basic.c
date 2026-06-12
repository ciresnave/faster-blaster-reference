/* Deterministic tests for clar2v_. */
#include "../test_common.h"

extern void clar2v_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *incx, float *c,
                    float _Complex *s, int *incc);

static void assert_complexf_eq(float _Complex actual, float expected_real, float expected_imag, float tol,
                               const char *label) {
    ASSERT_EQ_FLT(__real__ actual, expected_real, tol, label);
    ASSERT_EQ_FLT(__imag__ actual, expected_imag, tol, label);
}

static void test_clar2v_basic(void) {
    TEST_SUITE("clar2v_ basic");

    TEST_CASE("applies the documented Hermitian rotation formulas");
    {
        int n = 1;
        int incx = 1;
        int incc = 1;
        float _Complex x[1] = {csetf(1.0F, 2.0F)};
        float _Complex y[1] = {csetf(3.0F, 4.0F)};
        float _Complex z[1] = {csetf(5.0F, 6.0F)};
        float c[1] = {2.0F};
        float _Complex s[1] = {csetf(1.0F, 1.0F)};

        clar2v_(&n, x, y, z, &incx, c, s, &incc);

        assert_complexf_eq(x[0], 13.0F, 3.0F, 1.0e-6F, "clar2v_ updates x from old x and conj(z)");
        assert_complexf_eq(y[0], 17.0F, 9.0F, 1.0e-6F, "clar2v_ updates y from old y and z");
        assert_complexf_eq(z[0], 11.0F, 9.0F, 1.0e-6F, "clar2v_ updates z from old x");
    }

    TEST_CASE("honors non-unit strides for all vectors and coefficients");
    {
        int n = 2;
        int incx = 2;
        int incc = 2;
        float _Complex x[4] = {csetf(1.0F, 1.0F), csetf(90.0F, 90.0F), csetf(2.0F, -1.0F), csetf(80.0F, 80.0F)};
        float _Complex y[4] = {csetf(2.0F, 0.0F), csetf(70.0F, 70.0F), csetf(-1.0F, 2.0F), csetf(60.0F, 60.0F)};
        float _Complex z[4] = {csetf(3.0F, 4.0F), csetf(50.0F, 50.0F), csetf(1.0F, -3.0F), csetf(40.0F, 40.0F)};
        float c[4] = {1.0F, 30.0F, 0.0F, 20.0F};
        float _Complex s[4] = {csetf(0.0F, 1.0F), csetf(10.0F, 10.0F), csetf(1.0F, 0.0F), csetf(5.0F, 5.0F)};

        clar2v_(&n, x, y, z, &incx, c, s, &incc);

        assert_complexf_eq(x[0], 5.0F, 4.0F, 1.0e-6F, "clar2v_ strided x[0]");
        assert_complexf_eq(y[0], 6.0F, -3.0F, 1.0e-6F, "clar2v_ strided y[0]");
        assert_complexf_eq(z[0], 4.0F, 3.0F, 1.0e-6F, "clar2v_ strided z[0]");
        assert_complexf_eq(x[2], 1.0F, 3.0F, 1.0e-6F, "clar2v_ strided x[2]");
        assert_complexf_eq(y[2], 1.0F, -3.0F, 1.0e-6F, "clar2v_ strided y[2]");
        assert_complexf_eq(z[2], -2.0F, 1.0F, 1.0e-6F, "clar2v_ strided z[2]");
        assert_complexf_eq(x[1], 90.0F, 90.0F, 0.0F, "clar2v_ leaves skipped x entries untouched");
        assert_complexf_eq(y[1], 70.0F, 70.0F, 0.0F, "clar2v_ leaves skipped y entries untouched");
        assert_complexf_eq(z[1], 50.0F, 50.0F, 0.0F, "clar2v_ leaves skipped z entries untouched");
        ASSERT_EQ_FLT(c[1], 30.0F, 0.0F, "clar2v_ leaves skipped c entries untouched");
        assert_complexf_eq(s[1], 10.0F, 10.0F, 0.0F, "clar2v_ leaves skipped s entries untouched");
    }

    TEST_CASE("zero length quick return preserves buffers");
    {
        int n = 0;
        int incx = 1;
        int incc = 1;
        float _Complex x[1] = {csetf(9.0F, 1.0F)};
        float _Complex y[1] = {csetf(8.0F, 2.0F)};
        float _Complex z[1] = {csetf(7.0F, 3.0F)};
        float c[1] = {6.0F};
        float _Complex s[1] = {csetf(5.0F, 4.0F)};

        clar2v_(&n, x, y, z, &incx, c, s, &incc);

        assert_complexf_eq(x[0], 9.0F, 1.0F, 0.0F, "clar2v_ zero length preserves x");
        assert_complexf_eq(y[0], 8.0F, 2.0F, 0.0F, "clar2v_ zero length preserves y");
        assert_complexf_eq(z[0], 7.0F, 3.0F, 0.0F, "clar2v_ zero length preserves z");
        ASSERT_EQ_FLT(c[0], 6.0F, 0.0F, "clar2v_ zero length preserves c");
        assert_complexf_eq(s[0], 5.0F, 4.0F, 0.0F, "clar2v_ zero length preserves s");
    }
}

int main(void) {
    srand(42);
    test_clar2v_basic();
    print_test_summary("clar2v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}