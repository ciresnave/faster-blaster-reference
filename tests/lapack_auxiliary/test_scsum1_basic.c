/* Deterministic tests for scsum1_. */
#include "../test_common.h"

extern float scsum1_(int *n, float _Complex *cx, int *incx);

static void test_scsum1_basic(void) {
    TEST_SUITE("scsum1_ basic");

    TEST_CASE("Sums the genuine complex magnitudes");
    {
        int n = 2;
        int incx = 1;
        float _Complex cx[2] = {csetf(3.0F, 4.0F), csetf(5.0F, 12.0F)};

        ASSERT_EQ_FLT(scsum1_(&n, cx, &incx), 18.0F, 1.0e-5F, "scsum1_ returns 5 + 13");
    }

    TEST_CASE("Honors non-unit strides");
    {
        int n = 2;
        int incx = 2;
        float _Complex cx[3] = {csetf(0.0F, 2.0F), csetf(9.0F, 9.0F), csetf(8.0F, 15.0F)};

        ASSERT_EQ_FLT(scsum1_(&n, cx, &incx), 19.0F, 1.0e-5F, "scsum1_ sums only the strided entries");
    }

    TEST_CASE("Zero length quick return produces zero sum");
    {
        int n = 0;
        int incx = 1;
        float _Complex cx[1] = {csetf(3.0F, 4.0F)};

        ASSERT_EQ_FLT(scsum1_(&n, cx, &incx), 0.0F, 1.0e-6F, "scsum1_ returns zero when n is zero");
    }

    TEST_CASE("NULL input returns zero for invalid vector pointer");
    {
        int n = 3;
        int incx = 1;

        ASSERT_EQ_FLT(scsum1_(&n, NULL, &incx), 0.0F, 1.0e-6F, "scsum1_ returns zero for NULL input");
    }
}

int main(void) {
    srand(42);
    test_scsum1_basic();
    print_test_summary("scsum1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
