/* Test for zgglse_ */
/* Generalized linear equality-constrained least squares (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zgglse_(int* m, int* n, int* p, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* c, double _Complex* d, double _Complex* x, double _Complex* work, int* lwork, int* info);

static void test_zgglse_basic(void) {
    TEST_SUITE("zgglse_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int p = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex c[1] = {0.0};
    double _Complex d[1] = {0.0};
    double _Complex x[1] = {0.0};
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c, d, x, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "zgglse_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zgglse_basic();
    print_test_summary("zgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
