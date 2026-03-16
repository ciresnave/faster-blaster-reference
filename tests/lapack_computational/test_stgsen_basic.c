/* Test for stgsen_ - reorder generalized real Schur form (single) */
#include "../test_common.h"
#include <stdlib.h>

extern void stgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, float *s,
                    const int *lds, float *t, const int *ldt, float *alphar, float *alphai, float *beta, float *q,
                    const int *ldq, float *z, const int *ldz, int *m, float *pl, float *pr, float *dif, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);

static void test_stgsen_input_validation(void) {
    TEST_SUITE("stgsen_ input validation");
    TEST_CASE("n < 0 gives info < 0 (n is 5th param -> info=-5)");
    {
        const int ijob = 0;
        const int wantq = 0;
        const int wantz = 0;
        const int sel[1] = {0};
        const int n = -1;
        const int lds = 1;
        const int ldt = 1;
        const int ldq = 1;
        const int ldz = 1;
        float s[1] = {1.0f};
        float t[1] = {1.0f};
        float alphar[1];
        float alphai[1];
        float beta[1];
        float q[1];
        float z[1];
        int m = 0;
        float pl = 0.0f;
        float pr = 0.0f;
        float dif[2];
        float work_q[1];
        int iwork_q[1];
        const int lwork = -1;
        const int liwork = -1;
        int info = 0;
        stgsen_(&ijob, &wantq, &wantz, sel, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl, &pr,
                dif, work_q, &lwork, iwork_q, &liwork, &info);
        ASSERT_TRUE(info < 0, "stgsen_: n=-1 gives info < 0");
    }
}

static void test_stgsen_n_zero(void) {
    TEST_SUITE("stgsen_ n=0 trivial case");
    TEST_CASE("n=0 -> m=0, info=0");
    {
        const int ijob = 0;
        const int wantq = 0;
        const int wantz = 0;
        const int n = 0;
        const int lds = 1;
        const int ldt = 1;
        const int ldq = 1;
        const int ldz = 1;
        float s[1] = {0.0f};
        float t[1] = {0.0f};
        float alphar[1];
        float alphai[1];
        float beta[1];
        float q[1];
        float z[1];
        int m = -1;
        float pl = 0.0f;
        float pr = 0.0f;
        float dif[2];
        float work[8];
        int iwork[4];
        const int lwork = 8;
        const int liwork = 4;
        int info = 0;
        /* select[] is empty for n=0, passing NULL-equivalent via zero-length array */
        const int dummy_select[1] = {0};
        stgsen_(&ijob, &wantq, &wantz, dummy_select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m,
                &pl, &pr, dif, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "stgsen_: n=0 returns info=0");
        ASSERT_EQ_INT(m, 0, "stgsen_: n=0 returns m=0");
    }
}

static void test_stgsen_reorder_diagonal(void) {
    TEST_SUITE("stgsen_ reordering");
    TEST_CASE("Reorder 2x2 diagonal Schur form (select=[1,0]) -> first eigval first");
    {
        /* S = diag(2, 3), T = diag(1, 1) -> eigenvalues 2/1=2 and 3/1=3
         * select=[1,0] -> move first eigenvalue (2/1) to front (already first)
         * Expected: m=1, info=0 */
        const int ijob = 0;
        const int wantq = 0;
        const int wantz = 0;
        const int select[2] = {1, 0};
        const int n = 2;
        const int lds = 2;
        const int ldt = 2;
        const int ldq = 2;
        const int ldz = 2;
        float s[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float t[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float alphar[2];
        float alphai[2];
        float beta[2];
        float q[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float z[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        int m = -1;
        float pl = 0.0f;
        float pr = 0.0f;
        float dif[2];
        const int lwork = -1;
        const int liwork = -1;
        int info = 0;
        float work_q[1];
        int iwork_q[1];
        stgsen_(&ijob, &wantq, &wantz, select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl,
                &pr, dif, work_q, &lwork, iwork_q, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "stgsen_: workspace query returns info=0");
        int opt_lwork = (int)work_q[0];
        int opt_liwork = iwork_q[0];
        if (opt_lwork < 1) {
            opt_lwork = 1;
        }
        if (opt_liwork < 1) {
            opt_liwork = 1;
        }
        float *work = (float *)malloc((size_t)opt_lwork * sizeof(float));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        float s2[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float t2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float q2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float z2[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        m = -1;
        stgsen_(&ijob, &wantq, &wantz, select, &n, s2, &lds, t2, &ldt, alphar, alphai, beta, q2, &ldq, z2, &ldz, &m,
                &pl, &pr, dif, work, &opt_lwork, iwork, &opt_liwork, &info);
        free(work);
        free(iwork);
        ASSERT_EQ_INT(info, 0, "stgsen_: reorder 2x2 returns info=0");
        ASSERT_EQ_INT(m, 1, "stgsen_: select=[1,0] gives m=1 selected eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_stgsen_input_validation();
    test_stgsen_n_zero();
    test_stgsen_reorder_diagonal();
    print_test_summary("stgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
