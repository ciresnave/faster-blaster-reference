/* Test for cgels_ */
/* Complex least squares QR solver (single) */
#include "../test_common.h"
#include <stdio.h>

extern void cgels_(char* trans, int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* work, int* lwork, int* info);

static void test_cgels_basic(void) {
    TEST_SUITE("cgels_ basic");
    TEST_CASE("Basic callability test");
    {
    char trans = 'N';
    int m = 1;
    int n = 1;
    int nrhs = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        cgels_(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "cgels_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cgels_basic();
    print_test_summary("cgels_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
