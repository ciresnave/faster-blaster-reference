/* Test for dgelss_ */
/* SVD-based least squares (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dgelss_(int* m, int* n, int* nrhs, double* a, int* lda, double* b, int* ldb, double* s, double* rcond, int* rank, double* work, int* lwork, int* info);

static void test_dgelss_basic(void) {
    TEST_SUITE("dgelss_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double s[1] = {0.0};
    double rcond[1] = {0.0};
    int rank = 0;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        dgelss_(&m, &n, &nrhs, a, &lda, b, &ldb, s, rcond, &rank, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgelss_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dgelss_basic();
    print_test_summary("dgelss_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
