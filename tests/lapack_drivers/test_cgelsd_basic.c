/* Test for cgelsd_ */
/* Divide-and-conquer SVD least squares (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cgelsd_(int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* s, float* rcond, int* rank, float _Complex* work, int* lwork, float* rwork, int* iwork, int* info);

static void test_cgelsd_basic(void) {
    TEST_SUITE("cgelsd_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float s[1] = {0.0f};
    float rcond[1] = {0.0f};
    int rank = 0;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    float rwork[1] = {0.0f};
    int iwork = 0;
    int info = 0;

        cgelsd_(&m, &n, &nrhs, a, &lda, b, &ldb, s, rcond, &rank, work, &lwork, rwork, &iwork, &info);
        ASSERT_TRUE(info == 0, "cgelsd_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cgelsd_basic();
    print_test_summary("cgelsd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
