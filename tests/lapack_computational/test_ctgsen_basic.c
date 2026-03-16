/* Test for ctgsen_ - reorder generalized complex Schur form (single complex)
 * Uses the CORRECT LAPACK signature (not the wrong geev-style in current impl).
 * Tests will fail until ctgsen_ is correctly implemented. */
#include "../test_common.h"
#include <stdlib.h>

/* CORRECT LAPACK ctgsen_ signature */
extern void ctgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float _Complex *alpha, float *beta, float _Complex *q, int *ldq,
                    float _Complex *z, int *ldz, int *m, float *pl, float *pr, float *dif, float _Complex *work,
                    int *lwork, int *iwork, int *liwork, int *info);

static void test_ctgsen_n_zero(void) {
    TEST_SUITE("ctgsen_ n=0 trivial case");
    TEST_CASE("n=0 -> m=0, info=0");
    {
        int ijob = 0;
        int wantq = 0;
        int wantz = 0;
        int n = 0;
        int lds = 1;
        int ldt = 1;
        int ldq = 1;
        int ldz = 1;
        float _Complex a[1] = {0.0f};
        float _Complex b[1] = {0.0f};
        float _Complex alpha[1];
        float beta[1];
        float _Complex q[1];
        float _Complex z[1];
        int m = -1;
        float pl = 0.0f;
        float pr = 0.0f;
        float dif[2];
        float _Complex work[8];
        int iwork[4];
        int lwork = 8;
        int liwork = 4;
        int info = 0;
        const int dummy_select[1] = {0};
        ctgsen_(&ijob, &wantq, &wantz, dummy_select, &n, a, &lds, b, &ldt, alpha, beta, q, &ldq, z, &ldz, &m, &pl, &pr,
                dif, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ctgsen_: n=0 returns info=0");
        ASSERT_EQ_INT(m, 0, "ctgsen_: n=0 returns m=0");
    }
}

static void test_ctgsen_reorder_diagonal(void) {
    TEST_SUITE("ctgsen_ reordering");
    TEST_CASE("Reorder 2x2 diagonal complex Schur form (select=[1,0]) -> m=1");
    {
        /* A = diag(2+0i, 3+0i), B = diag(1+0i, 1+0i)
         * Eigenvalues: alpha[0]/beta[0]=2, alpha[1]/beta[1]=3
         * select=[1,0] -> move first eigenvalue to front -> m=1 */
        int ijob = 0;
        int wantq = 0;
        int wantz = 0;
        const int select[2] = {1, 0};
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldq = 2;
        int ldz = 2;
        /* Column-major 2x2 diagonal, real parts only */
        float _Complex a[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float _Complex b[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float _Complex alpha[2];
        float beta[2];
        float _Complex q[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float _Complex z_m[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        int m = -1;
        float pl = 0.0f;
        float pr = 0.0f;
        float dif[2];
        int lwork = -1;
        int liwork = -1;
        int info = 0;
        float _Complex work_q[1];
        int iwork_q[1];
        ctgsen_(&ijob, &wantq, &wantz, select, &n, a, &lda, b, &ldb, alpha, beta, q, &ldq, z_m, &ldz, &m, &pl, &pr, dif,
                work_q, &lwork, iwork_q, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ctgsen_: workspace query returns info=0");
        int opt_lwork = (int)((float *)work_q)[0];
        int opt_liwork = iwork_q[0];
        if (opt_lwork < 1) {
            opt_lwork = 1;
        }
        if (opt_liwork < 1) {
            opt_liwork = 1;
        }
        float _Complex *work = (float _Complex *)malloc((size_t)opt_lwork * sizeof(float _Complex));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        float _Complex a2[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float _Complex b2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float _Complex q2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float _Complex z2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        m = -1;
        ctgsen_(&ijob, &wantq, &wantz, select, &n, a2, &lda, b2, &ldb, alpha, beta, q2, &ldq, z2, &ldz, &m, &pl, &pr,
                dif, work, &opt_lwork, iwork, &opt_liwork, &info);
        free(work);
        free(iwork);
        ASSERT_EQ_INT(info, 0, "ctgsen_: reorder 2x2 returns info=0");
        ASSERT_EQ_INT(m, 1, "ctgsen_: select=[1,0] gives m=1 selected eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_ctgsen_n_zero();
    test_ctgsen_reorder_diagonal();
    print_test_summary("ctgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
