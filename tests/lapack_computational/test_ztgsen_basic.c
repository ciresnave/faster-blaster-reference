/* Test for ztgsen_ - reorder generalized complex Schur form (double complex)
 * Uses the CORRECT LAPACK signature (not the wrong geev-style in current impl).
 * Tests will fail until ztgsen_ is correctly implemented. */
#include "../test_common.h"
#include <stdlib.h>

/* CORRECT LAPACK ztgsen_ signature */
extern void ztgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double _Complex *alpha, double *beta, double _Complex *q, int *ldq,
                    double _Complex *z, int *ldz, int *m, double *pl, double *pr, double *dif, double _Complex *work,
                    int *lwork, int *iwork, int *liwork, int *info);

static void test_ztgsen_n_zero(void) {
    TEST_SUITE("ztgsen_ n=0 trivial case");
    TEST_CASE("n=0 -> m=0, info=0");
    {
        int ijob = 0;
        int wantq = 0;
        int wantz = 0;
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ldq = 1;
        int ldz = 1;
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double _Complex alpha[1];
        double beta[1];
        double _Complex q[1];
        double _Complex z[1];
        int m = -1;
        double pl = 0.0;
        double pr = 0.0;
        double dif[2];
        double _Complex work[8];
        int iwork[4];
        int lwork = 8;
        int liwork = 4;
        int info = 0;
        const int dummy_select[1] = {0};
        ztgsen_(&ijob, &wantq, &wantz, dummy_select, &n, a, &lda, b, &ldb, alpha, beta, q, &ldq, z, &ldz, &m, &pl, &pr,
                dif, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ztgsen_: n=0 returns info=0");
        ASSERT_EQ_INT(m, 0, "ztgsen_: n=0 returns m=0");
    }
}

static void test_ztgsen_reorder_diagonal(void) {
    TEST_SUITE("ztgsen_ reordering");
    TEST_CASE("Reorder 2x2 diagonal Schur form (select=[1,0]) -> m=1");
    {
        int ijob = 0;
        int wantq = 0;
        int wantz = 0;
        const int select[2] = {1, 0};
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldq = 2;
        int ldz = 2;
        double _Complex a[4] = {2.0, 0.0, 0.0, 3.0};
        double _Complex b[4] = {1.0, 0.0, 0.0, 1.0};
        double _Complex alpha[2];
        double beta[2];
        double _Complex q[4] = {1.0, 0.0, 0.0, 1.0};
        double _Complex z_m[4] = {1.0, 0.0, 0.0, 1.0};
        int m = -1;
        double pl = 0.0;
        double pr = 0.0;
        double dif[2];
        int lwork = -1;
        int liwork = -1;
        int info = 0;
        double _Complex work_q[1];
        int iwork_q[1];
        ztgsen_(&ijob, &wantq, &wantz, select, &n, a, &lda, b, &ldb, alpha, beta, q, &ldq, z_m, &ldz, &m, &pl, &pr, dif,
                work_q, &lwork, iwork_q, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ztgsen_: workspace query returns info=0");
        int opt_lwork = (int)((double *)work_q)[0];
        int opt_liwork = iwork_q[0];
        if (opt_lwork < 1) {
            opt_lwork = 1;
        }
        if (opt_liwork < 1) {
            opt_liwork = 1;
        }
        double _Complex *work = (double _Complex *)malloc((size_t)opt_lwork * sizeof(double _Complex));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        double _Complex a2[4] = {2.0, 0.0, 0.0, 3.0};
        double _Complex b2[4] = {1.0, 0.0, 0.0, 1.0};
        double _Complex q2[4] = {1.0, 0.0, 0.0, 1.0};
        double _Complex z2[4] = {1.0, 0.0, 0.0, 1.0};
        m = -1;
        ztgsen_(&ijob, &wantq, &wantz, select, &n, a2, &lda, b2, &ldb, alpha, beta, q2, &ldq, z2, &ldz, &m, &pl, &pr,
                dif, work, &opt_lwork, iwork, &opt_liwork, &info);
        free(work);
        free(iwork);
        ASSERT_EQ_INT(info, 0, "ztgsen_: reorder 2x2 returns info=0");
        ASSERT_EQ_INT(m, 1, "ztgsen_: select=[1,0] gives m=1 selected eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_ztgsen_n_zero();
    test_ztgsen_reorder_diagonal();
    print_test_summary("ztgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
