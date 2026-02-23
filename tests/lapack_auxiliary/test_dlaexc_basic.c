/* Test for dlaexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaexc_(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2, double *work, int *info);

static void test_dlaexc_basic(void) {
    TEST_SUITE("dlaexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantq = 0;
    int n = 0;
    double t[1] = {0.0};
    int ldt = 0;
    double q[1] = {0.0};
    int ldq = 1;
    int j1 = 0;
    int n1 = 0;
    int n2 = 0;
    double work[1] = {0.0};
    int info = 0;
        dlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);
    ASSERT_TRUE(info == 0, "dlaexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaexc_basic();
    print_test_summary("dlaexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
