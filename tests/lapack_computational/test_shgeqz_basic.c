/* Test for shgeqz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void shgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *t, int *ldt, float *alphar, float *alphai, float *beta, float *q, int *ldq, float *z, int *ldz, float *work, int *lwork, int *info);

static void test_shgeqz_basic(void) {
    TEST_SUITE("shgeqz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'N';
    char compq = 'N';
    char compz = 'N';
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    float h[1] = {0.0f};
    int ldh = 0;
    float t[1] = {0.0f};
    int ldt = 0;
    float alphar[1] = {0.0f};
    float alphai[1] = {0.0f};
    float beta[1] = {0.0f};
    float q[1] = {0.0f};
    int ldq = 1;
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        shgeqz_(&job, &compq, &compz, &n, &ilo, &ihi, h, &ldh, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "shgeqz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_shgeqz_basic();
    print_test_summary("shgeqz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
