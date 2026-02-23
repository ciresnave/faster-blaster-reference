/* Test for slaqr2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaqr2_(int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz, int *ihiz, float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *w, int *ldw, float *a, int *lda, int *ldb, float *b, int *ldb_b, float *work, int *lwork);

static void test_slaqr2_basic(void) {
    TEST_SUITE("slaqr2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int wantz = 0;
    int n = 0;
    int ktop = 0;
    int kbot = 0;
    int nw = 0;
    float h[1] = {0.0f};
    int ldh = 0;
    int iloz = 0;
    int ihiz = 0;
    float z[1] = {0.0f};
    int ldz = 1;
    int ns = 0;
    int nd = 0;
    float sr[1] = {0.0f};
    float si[1] = {0.0f};
    float w[1] = {0.0f};
    int ldw = 0;
    float a[1] = {0.0f};
    int lda = 1;
    int ldb = 1;
    float b[1] = {0.0f};
    int ldb_b = 0;
    float work[1] = {0.0f};
    int lwork = 1;
        slaqr2_(&wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, w, &ldw, a, &lda, &ldb, b, &ldb_b, work, &lwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slaqr2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaqr2_basic();
    print_test_summary("slaqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
