/* Test for zgels_ */
/* Complex least squares QR solver (double) */
#include "../test_common.h"
#include <stdio.h>

extern void zgels_(char* trans, int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* work, int* lwork, int* info);

static void test_zgels_basic(void) {
    TEST_SUITE("zgels_ basic");
    TEST_CASE("Basic callability test");
    {
    char trans = 'N';
    int m = 1;
    int n = 1;
    int nrhs = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        zgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "zgels_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zgels_basic();
    print_test_summary("zgels_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
