/* Test for sbdsqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d, float *e, float *VT, const int *ldvt, float *U, const int *ldu, float *C, const int *ldc, float *work, int *info);

static void test_sbdsqr_basic(void) {
    TEST_SUITE("sbdsqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int ncvt = 0;
    int nru = 0;
    int ncc = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float VT[1] = {0.0f};
    int ldvt = 1;
    float U[1] = {0.0f};
    int ldu = 1;
    float C[1] = {0.0f};
    int ldc = 1;
    float work[1] = {0.0f};
    int info = 0;
        sbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, VT, &ldvt, U, &ldu, C, &ldc, work, &info);
    ASSERT_TRUE(info == 0, "sbdsqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sbdsqr_basic();
    print_test_summary("sbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
