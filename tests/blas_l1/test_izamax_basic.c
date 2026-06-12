/* Individual test for izamax_ (index of max |Re|+|Im| for double complex) */
#include "../test_common.h"
#include <stdio.h>

extern int izamax_(int *n, const double _Complex *zx, int *incx);

static void test_izamax_basic(void) {
    TEST_SUITE("izamax_ basic");

    {
        TEST_CASE("izamax([(1+0i),(0+5i),(2+2i)]) = 2 (1-based, |0|+|5|=5 largest)");
        int n = 3, incx = 1;
        double _Complex zx[3] = {
            1.0 + 0.0 * _Complex_I,
            0.0 + 5.0 * _Complex_I,
            2.0 + 2.0 * _Complex_I
        };
        int result = izamax_(&n, zx, &incx);
        ASSERT_EQ_INT(result, 2, "izamax([(1+0i),(0+5i),(2+2i)]) == 2");
    }

    {
        TEST_CASE("izamax([(3+4i)]) = 1");
        int n = 1, incx = 1;
        double _Complex zx[1] = {3.0 + 4.0 * _Complex_I};
        int result = izamax_(&n, zx, &incx);
        ASSERT_EQ_INT(result, 1, "izamax([(3+4i)]) == 1");
    }

    {
        TEST_CASE("uses Euclidean magnitude for complex comparison");
        int n = 2;
        int incx = 1;
        double _Complex zx[2] = {5.0 + 0.0 * _Complex_I, 3.0 + 3.0 * _Complex_I};
        int result = izamax_(&n, zx, &incx);

        ASSERT_EQ_INT(result, 1, "izamax uses cabs semantics");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        double _Complex zx[1] = {NAN - (INFINITY * _Complex_I)};
        int result = izamax_(&n, zx, &incx);

        ASSERT_EQ_INT(result, 0, "izamax zero length == 0");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        double _Complex zx[2] = {1.0 + 1.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        int result = izamax_(&n, zx, &incx);

        ASSERT_EQ_INT(result, 0, "izamax invalid stride == 0");
    }

    {
        TEST_CASE("honors non-unit stride and returns 1-based index");
        int n = 3;
        int incx = 2;
        double _Complex zx[5] = {1.0 + 0.0 * _Complex_I, 9.0 + 0.0 * _Complex_I, 0.0 + 4.0 * _Complex_I,
                                 8.0 + 0.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        int result = izamax_(&n, zx, &incx);

        ASSERT_EQ_INT(result, 3, "izamax strided vector == 3");
    }

    {
        TEST_CASE("first maximum wins when magnitudes tie");
        int n = 3;
        int incx = 1;
        double _Complex zx[3] = {3.0 + 4.0 * _Complex_I, 4.0 + 3.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
        int result = izamax_(&n, zx, &incx);

        ASSERT_EQ_INT(result, 1, "izamax tie keeps first maximum");
    }

    {
        TEST_CASE("offset subset index uses only embedded window");
        int n = 3;
        int incx = 2;
        double _Complex zx[7] = {20.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I,  30.0 + 0.0 * _Complex_I,
                                 0.0 + 6.0 * _Complex_I,  40.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I,
                                 50.0 + 0.0 * _Complex_I};
        int result = izamax_(&n, &zx[1], &incx);

        ASSERT_EQ_INT(result, 2, "izamax offset subset == 2");
    }
}

int main(void) {
    srand(42);
    test_izamax_basic();
    print_test_summary("izamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
