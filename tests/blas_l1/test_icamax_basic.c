/* Individual test for icamax_ (index of max |Re|+|Im| for single complex) */
#include "../test_common.h"
#include <stdio.h>

extern int icamax_(int *n, const float _Complex *cx, int *incx);

static void test_icamax_basic(void) {
    TEST_SUITE("icamax_ basic");

    {
        TEST_CASE("icamax([(1+1i),(3+3i),(2+2i)]) = 2 (1-based, max |Re|+|Im|=6 at index 2)");
        int n = 3, incx = 1;
        float _Complex cx[3] = {
            1.0f + 1.0f * _Complex_I,
            3.0f + 3.0f * _Complex_I,
            2.0f + 2.0f * _Complex_I
        };
        int result = icamax_(&n, cx, &incx);
        ASSERT_EQ_INT(result, 2, "icamax([(1+1i),(3+3i),(2+2i)]) == 2");
    }

    {
        TEST_CASE("icamax([(5+0i)]) = 1");
        int n = 1, incx = 1;
        float _Complex cx[1] = {5.0f + 0.0f * _Complex_I};
        int result = icamax_(&n, cx, &incx);
        ASSERT_EQ_INT(result, 1, "icamax([(5+0i)]) == 1");
    }

    {
        TEST_CASE("uses Euclidean magnitude for complex comparison");
        int n = 2;
        int incx = 1;
        float _Complex cx[2] = {5.0f + 0.0f * _Complex_I, 3.0f + 3.0f * _Complex_I};
        int result = icamax_(&n, cx, &incx);

        ASSERT_EQ_INT(result, 1, "icamax uses cabsf semantics");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        float _Complex cx[1] = {NAN - (INFINITY * _Complex_I)};
        int result = icamax_(&n, cx, &incx);

        ASSERT_EQ_INT(result, 0, "icamax zero length == 0");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        float _Complex cx[2] = {1.0f + 1.0f * _Complex_I, 2.0f + 0.0f * _Complex_I};
        int result = icamax_(&n, cx, &incx);

        ASSERT_EQ_INT(result, 0, "icamax invalid stride == 0");
    }

    {
        TEST_CASE("honors non-unit stride and returns 1-based index");
        int n = 3;
        int incx = 2;
        float _Complex cx[5] = {1.0f + 0.0f * _Complex_I, 9.0f + 0.0f * _Complex_I, 0.0f + 4.0f * _Complex_I,
                                8.0f + 0.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        int result = icamax_(&n, cx, &incx);

        ASSERT_EQ_INT(result, 3, "icamax strided vector == 3");
    }

    {
        TEST_CASE("first maximum wins when magnitudes tie");
        int n = 3;
        int incx = 1;
        float _Complex cx[3] = {3.0f + 4.0f * _Complex_I, 4.0f + 3.0f * _Complex_I, 1.0f + 0.0f * _Complex_I};
        int result = icamax_(&n, cx, &incx);

        ASSERT_EQ_INT(result, 1, "icamax tie keeps first maximum");
    }

    {
        TEST_CASE("offset subset index uses only embedded window");
        int n = 3;
        int incx = 2;
        float _Complex cx[7] = {20.0f + 0.0f * _Complex_I, 1.0f + 0.0f * _Complex_I,  30.0f + 0.0f * _Complex_I,
                                0.0f + 6.0f * _Complex_I,  40.0f + 0.0f * _Complex_I, 4.0f + 0.0f * _Complex_I,
                                50.0f + 0.0f * _Complex_I};
        int result = icamax_(&n, &cx[1], &incx);

        ASSERT_EQ_INT(result, 2, "icamax offset subset == 2");
    }
}

int main(void) {
    srand(42);
    test_icamax_basic();
    print_test_summary("icamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
