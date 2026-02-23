/* Test for sgelss_ */
/* SVD-based least squares (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void sgelss_(int* m, int* n, int* nrhs, float* a, int* lda, float* b, int* ldb, float* s, float* rcond, int* rank, float* work, int* lwork, int* info);

static void test_sgelss_basic(void) {
    TEST_SUITE("sgelss_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float s[1] = {0.0f};
    float rcond[1] = {0.0f};
    int rank = 0;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        sgelss_(&m, &n, &nrhs, a, &lda, b, &ldb, s, rcond, &rank, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sgelss_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_sgelss_basic();
    print_test_summary("sgelss_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
