/* Test for slaqr0_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi, int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info);

static void test_slaqr0_basic(void) {
    TEST_SUITE("slaqr0_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantt = 0;
    int wantz = 0;
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    float h[1] = {0.0f};
    int ldh = 0;
    float wr[1] = {0.0f};
    float wi[1] = {0.0f};
    int iloz = 0;
    int ihiz = 0;
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        slaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "slaqr0_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaqr0_basic();
    print_test_summary("slaqr0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
