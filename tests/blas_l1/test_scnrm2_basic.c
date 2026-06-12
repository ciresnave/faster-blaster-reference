/* Individual test for scnrm2_ (Euclidean norm of single complex vector) */
#include "../test_common.h"
#include <stdio.h>

extern float scnrm2_(int *n, const float _Complex *cx, int *incx);

static void test_scnrm2_basic(void) {
    TEST_SUITE("scnrm2_ basic");

    {
        TEST_CASE("norm([(3+4i)]) = 5.0f");
        int n = 1, incx = 1;
        float _Complex cx[1] = {3.0f + 4.0f * _Complex_I};
        float result = scnrm2_(&n, cx, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "scnrm2([3+4i]) == 5");
    }

    {
        TEST_CASE("norm([(1+0i),(0+1i)]) = sqrt(2)");
        int n = 2, incx = 1;
        float _Complex cx[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        float result = scnrm2_(&n, cx, &incx);
        ASSERT_EQ_FLT(result, 1.41421356f, 1e-5f, "scnrm2([1+0i,0+1i]) == sqrt(2)");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        float _Complex cx[1] = {NAN - (INFINITY * _Complex_I)};
        float result = scnrm2_(&n, cx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "scnrm2 zero length == 0");
    }

    {
        TEST_CASE("honors non-unit stride");
        int n = 2;
        int incx = 2;
        float _Complex cx[3] = {3.0f + 4.0f * _Complex_I, 20.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float result = scnrm2_(&n, cx, &incx);

        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "scnrm2 non-unit stride == 5");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        float _Complex cx[2] = {3.0f + 4.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float result = scnrm2_(&n, cx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "scnrm2 invalid stride == 0");
    }

    {
        TEST_CASE("offset subset norm uses only embedded window");
        int n = 2;
        int incx = 2;
        float _Complex cx[5] = {9.0f + 0.0f * _Complex_I, 2.0f + 0.0f * _Complex_I, 7.0f + 0.0f * _Complex_I,
                                0.0f + 3.0f * _Complex_I, 5.0f + 0.0f * _Complex_I};
        float result = scnrm2_(&n, &cx[1], &incx);

        ASSERT_EQ_FLT(result, 3.6055513f, 1e-5f, "scnrm2 offset subset == sqrt(13)");
    }
}

int main(void) {
    srand(42);
    test_scnrm2_basic();
    print_test_summary("scnrm2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
