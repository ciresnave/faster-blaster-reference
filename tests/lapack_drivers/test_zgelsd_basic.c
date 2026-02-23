/* Test for zgelsd_ */
/* Divide-and-conquer SVD least squares (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zgelsd_(int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* s, double* rcond, int* rank, double _Complex* work, int* lwork, double* rwork, int* iwork, int* info);

static void test_zgelsd_basic(void) {
    TEST_SUITE("zgelsd_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double s[1] = {0.0};
    double rcond[1] = {0.0};
    int rank = 0;
    double _Complex work[1] = {0.0};
    int lwork = 1;
    double rwork[1] = {0.0};
    int iwork = 0;
    int info = 0;

        zgelsd_(&m, &n, &nrhs, a, &lda, b, &ldb, s, rcond, &rank, work, &lwork, rwork, &iwork, &info);
        ASSERT_TRUE(info == 0, "zgelsd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zgelsd_basic();
    print_test_summary("zgelsd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
