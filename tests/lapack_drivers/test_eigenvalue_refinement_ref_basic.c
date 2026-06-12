/* Test for shseqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                    float *z, int *ldz, float *work, int *lwork, int *info);

static void test_shseqr_basic(void) {
    TEST_SUITE("shseqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char job = 'E';
    char compz = 'N';
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    float h[1] = {0};
    int ldh = 1;
    float wr[1] = {0};
    float wi[1] = {0};
    float z[1] = {0};
    int ldz = 1;
    float work[1] = {0};
    int lwork = 1;
    int info = 0;

    shseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, z, &ldz, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "shseqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_shseqr_basic();
    print_test_summary("shseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
