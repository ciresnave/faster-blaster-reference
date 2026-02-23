/* Test for ssbgvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);

static void test_ssbgvx_basic(void) {
    TEST_SUITE("ssbgvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobz = 'N';
    char range = 'N';
    char uplo = 'N';
    int n = 0;
    int ka = 0;
    int kb = 0;
    float ab[1] = {0.0f};
    int ldab = 0;
    float bb[1] = {0.0f};
    int ldbb = 0;
    float q[1] = {0.0f};
    int ldq = 1;
    float vl[1] = {0.0f};
    float vu[1] = {0.0f};
    int il = 0;
    int iu = 0;
    float abstol[1] = {0.0f};
    int m = 0;
    float w[1] = {0.0f};
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int iwork = 0;
    int ifail = 0;
    int info = 0;
        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, vl, vu, &il, &iu, abstol, &m, w, z, &ldz, work, &iwork, &ifail, &info);
    ASSERT_TRUE(info == 0, "ssbgvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssbgvx_basic();
    print_test_summary("ssbgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
