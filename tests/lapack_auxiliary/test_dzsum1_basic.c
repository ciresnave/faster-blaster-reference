/* Deterministic tests for dzsum1_. */
#include "../test_common.h"

extern double dzsum1_(int *n, double _Complex *cx, int *incx);

static void test_dzsum1_basic(void) {
    TEST_SUITE("dzsum1_ basic");

    TEST_CASE("Sums the genuine complex magnitudes");
    {
        int n = 2;
        int incx = 1;
        double _Complex cx[2] = {cset(3.0, 4.0), cset(5.0, 12.0)};

        ASSERT_EQ_DBL(dzsum1_(&n, cx, &incx), 18.0, 1.0e-12, "dzsum1_ returns 5 + 13");
    }

    TEST_CASE("Honors non-unit strides");
    {
        int n = 2;
        int incx = 2;
        double _Complex cx[3] = {cset(0.0, 2.0), cset(1.0, 1.0), cset(8.0, 15.0)};

        ASSERT_EQ_DBL(dzsum1_(&n, cx, &incx), 19.0, 1.0e-12, "dzsum1_ sums only the strided entries");
    }

    TEST_CASE("Zero length quick return produces zero sum");
    {
        int n = 0;
        int incx = 1;
        double _Complex cx[1] = {cset(3.0, 4.0)};

        ASSERT_EQ_DBL(dzsum1_(&n, cx, &incx), 0.0, 1.0e-12, "dzsum1_ returns zero when n is zero");
    }

    TEST_CASE("NULL input returns zero for invalid vector pointer");
    {
        int n = 3;
        int incx = 1;

        ASSERT_EQ_DBL(dzsum1_(&n, NULL, &incx), 0.0, 1.0e-12, "dzsum1_ returns zero for NULL input");
    }
}

int main(void) {
    srand(42);
    test_dzsum1_basic();
    print_test_summary("dzsum1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
