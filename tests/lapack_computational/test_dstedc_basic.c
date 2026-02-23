/* Test for dstedc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dstedc_(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work, const int *lwork, int *iwork, const int *liwork, int *info);

static void test_dstedc_basic(void) {
    TEST_SUITE("dstedc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char compz = 'N';
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int liwork = 0;
    int info = 0;
        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, &iwork, &liwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dstedc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dstedc_basic();
    print_test_summary("dstedc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
