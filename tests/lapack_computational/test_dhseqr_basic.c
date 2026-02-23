/* Test for dhseqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dhseqr_(const char *job, const char *compz, const int *n, const int *ilo, const int *ihi, double *H, const int *ldh, double *wr, double *wi, double *z, const int *ldz, double *work, const int *lwork, int *info);

static void test_dhseqr_basic(void) {
    TEST_SUITE("dhseqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'N';
    char compz = 'N';
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    double H[1] = {0.0};
    int ldh = 0;
    double wr[1] = {0.0};
    double wi[1] = {0.0};
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dhseqr_(&job, &compz, &n, &ilo, &ihi, H, &ldh, wr, wi, z, &ldz, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dhseqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dhseqr_basic();
    print_test_summary("dhseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
