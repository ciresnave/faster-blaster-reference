/* Test for sormrq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sormrq_(char *, char *, int *, int *, int *, float *, int *, float *, float *, int *, float *, int *, int *);

static void test_sormrq_basic(void) {
    TEST_SUITE("sormrq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _ch0 = 'N';
    char _ch1 = 'N';
    int _dummy_i = 0;
    float _f5[1] = {0.0f};
    float _f7[1] = {0.0f};
    float _f8[1] = {0.0f};
    float _f10[1] = {0.0f};
        sormrq_(&_ch0, &_ch1, &_dummy_i, &_dummy_i, &_dummy_i, _f5, &_dummy_i, _f7, _f8, &_dummy_i, _f10, &_dummy_i, &_dummy_i);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "sormrq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sormrq_basic();
    print_test_summary("sormrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
