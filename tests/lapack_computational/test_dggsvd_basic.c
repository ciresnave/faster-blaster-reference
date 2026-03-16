/* Test for dggsvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggsvd_(char *jobu, char *jobv, char *jobq,
    int *m, int *n, int *p, int *k, int *l,
    double *a, int *lda, double *b, int *ldb,
    double *alpha, double *beta,
    double *u, int *ldu, double *v, int *ldv, double *q, int *ldq,
    double *work, int *iwork, int *info);

static void test_dggsvd_basic(void) {
    TEST_SUITE("dggsvd_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        char jobu = 'N', jobv = 'N', jobq = 'N';
        int m = -1, n = 0, p = 0, k = 0, l = 0, lda = 1, ldb = 1, ldu = 1, ldv = 1, ldq = 1, info = 0;
        int iwork[1] = {0};
        double a[1] = {0}, b[1] = {0}, alpha[1] = {0}, beta_[1] = {0};
        double u[1] = {0}, v[1] = {0}, q[1] = {0}, work[1] = {0};
        dggsvd_(&jobu, &jobv, &jobq, &m, &n, &p, &k, &l,
                a, &lda, b, &ldb, alpha, beta_, u, &ldu, v, &ldv, q, &ldq, work, iwork, &info);
        ASSERT_TRUE(info < 0, "dggsvd_ validates negative m (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dggsvd_basic();
    print_test_summary("dggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
