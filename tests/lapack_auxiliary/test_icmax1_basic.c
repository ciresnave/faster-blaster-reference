/* Deterministic tests for icmax1_. */
#include "../test_common.h"

extern int icmax1_(int *n, float _Complex *cx, int *incx);

static void test_icmax1_basic(void) {
    TEST_SUITE("icmax1_ basic");

    TEST_CASE("Finds the element with the largest genuine magnitude");
    {
        int n = 3;
        int incx = 1;
        float _Complex cx[3] = {csetf(3.0F, 4.0F), csetf(6.0F, 0.0F), csetf(0.0F, 5.5F)};

        ASSERT_EQ_INT(2, icmax1_(&n, cx, &incx), "icmax1_ uses the genuine complex magnitude");
    }

    TEST_CASE("Returns the first index on ties with a stride");
    {
        int n = 2;
        int incx = 2;
        float _Complex cx[3] = {csetf(3.0F, 4.0F), csetf(1.0F, 1.0F), csetf(-5.0F, 0.0F)};

        ASSERT_EQ_INT(1, icmax1_(&n, cx, &incx), "icmax1_ keeps the first tied maximum");
    }
}

int main(void) {
    srand(42);
    test_icmax1_basic();
    print_test_summary("icmax1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
