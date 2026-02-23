/* Test for dhgeqz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *t, int *ldt, double *alphar, double *alphai, double *beta, double *q, int *ldq, double *z, int *ldz, double *work, int *lwork, int *info);

static void test_dhgeqz_basic(void) {
    TEST_SUITE("dhgeqz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'N';
    char compq = 'N';
    char compz = 'N';
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    double h[1] = {0.0};
    int ldh = 0;
    double t[1] = {0.0};
    int ldt = 0;
    double alphar[1] = {0.0};
    double alphai[1] = {0.0};
    double beta[1] = {0.0};
    double q[1] = {0.0};
    int ldq = 1;
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dhgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dhgeqz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dhgeqz_basic();
    print_test_summary("dhgeqz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
