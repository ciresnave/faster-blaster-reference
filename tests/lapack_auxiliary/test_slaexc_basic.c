/* Test for slaexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaexc_(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1, int *n2, float *work, int *info);

static void test_slaexc_basic(void) {
    TEST_SUITE("slaexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantq = 0;
    int n = 0;
    float t[1] = {0.0f};
    int ldt = 0;
    float q[1] = {0.0f};
    int ldq = 1;
    int j1 = 0;
    int n1 = 0;
    int n2 = 0;
    float work[1] = {0.0f};
    int info = 0;
        slaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);
    ASSERT_TRUE(info == 0, "slaexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaexc_basic();
    print_test_summary("slaexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
