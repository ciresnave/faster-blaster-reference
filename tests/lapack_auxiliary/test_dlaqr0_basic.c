/* Test for dlaqr0_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi, int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info);

static void test_dlaqr0_basic(void) {
    TEST_SUITE("dlaqr0_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantt = 0;
    int wantz = 0;
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    double h[1] = {0.0};
    int ldh = 0;
    double wr[1] = {0.0};
    double wi[1] = {0.0};
    int iloz = 0;
    int ihiz = 0;
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dlaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dlaqr0_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaqr0_basic();
    print_test_summary("dlaqr0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
