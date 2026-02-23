/* Individual test for srange_ */
#include "../test_common.h"
#include <stdio.h>

extern void srange_(const int *n, const float *start, const float *step, float *x);

static void test_srange_basic(void) {
    TEST_CASE("srange: n=4, start=1.0, step=2.0 -> [1,3,5,7]");
    {
        int n = 4;
        float start = 1.0f, step = 2.0f;
        float x[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float expected[4] = {1.0f, 3.0f, 5.0f, 7.0f};
        srange_(&n, &start, &step, x);
        ASSERT_TRUE(compare_float_array(x, expected, 4, 1e-6f), "srange [1,3,5,7] mismatch");
    }

    TEST_CASE("srange: n=3, start=0.0, step=1.0 -> [0,1,2]");
    {
        int n = 3;
        float start = 0.0f, step = 1.0f;
        float x[3] = {0.0f, 0.0f, 0.0f};
        float expected[3] = {0.0f, 1.0f, 2.0f};
        srange_(&n, &start, &step, x);
        ASSERT_TRUE(compare_float_array(x, expected, 3, 1e-6f), "srange [0,1,2] mismatch");
    }

    TEST_CASE("srange: n=1, start=5.0, step=3.0 -> [5]");
    {
        int n = 1;
        float start = 5.0f, step = 3.0f;
        float x[1] = {0.0f};
        float expected[1] = {5.0f};
        srange_(&n, &start, &step, x);
        ASSERT_TRUE(compare_float_array(x, expected, 1, 1e-6f), "srange single element");
    }
}

int main(void) {
    test_srange_basic();
    print_test_summary("srange_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
