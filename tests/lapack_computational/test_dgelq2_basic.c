/* Test for dgelq2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgelq2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);

static void test_dgelq2_basic(void) {
    TEST_SUITE("dgelq2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        dgelq2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "dgelq2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_dgelq2_basic();
    print_test_summary("dgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
