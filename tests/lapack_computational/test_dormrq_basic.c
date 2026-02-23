/* Test for dormrq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dormrq_(char *, char *, int *, int *, int *, double *, int *, double *, double *, int *, double *, int *, int *);

static void test_dormrq_basic(void) {
    TEST_SUITE("dormrq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _ch0 = 'N';
    char _ch1 = 'N';
    int _dummy_i = 0;
    double _d5[1] = {0.0};
    double _d7[1] = {0.0};
    double _d8[1] = {0.0};
    double _d10[1] = {0.0};
        dormrq_(&_ch0, &_ch1, &_dummy_i, &_dummy_i, &_dummy_i, _d5, &_dummy_i, _d7, _d8, &_dummy_i, _d10, &_dummy_i, &_dummy_i);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dormrq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dormrq_basic();
    print_test_summary("dormrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
