/* Test for sggsvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggsvd_(char *jobu, char *jobv, char *jobq,
    int *m, int *n, int *p, int *k, int *l,
    float *a, int *lda, float *b, int *ldb,
    float *alpha, float *beta,
    float *u, int *ldu, float *v, int *ldv, float *q, int *ldq,
    float *work, int *iwork, int *info);

static void test_sggsvd_basic(void) {
    TEST_SUITE("sggsvd_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        char jobu = 'N', jobv = 'N', jobq = 'N';
        int m = -1, n = 0, p = 0, k = 0, l = 0, lda = 1, ldb = 1, ldu = 1, ldv = 1, ldq = 1, info = 0;
        int iwork[1] = {0};
        float a[1] = {0}, b[1] = {0}, alpha[1] = {0}, beta_[1] = {0};
        float u[1] = {0}, v[1] = {0}, q[1] = {0}, work[1] = {0};
        sggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l,
                a, &lda, b, &ldb, alpha, beta_, u, &ldu, v, &ldv, q, &ldq, work, iwork, &info);
        ASSERT_TRUE(info < 0, "sggsvd_ validates negative m (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_sggsvd_basic();
    print_test_summary("sggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
