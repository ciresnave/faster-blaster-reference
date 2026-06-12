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
    TEST_CASE("n=0 -> m=0, info=0, pl=pr=1, dif=0");
    {
        const int ijob = 4;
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
        float work[16];
        int iwork[6];
        const int lwork = 16;
        const int liwork = 6;
        int info = 0;
        /* select[] is empty for n=0, passing NULL-equivalent via zero-length array */
        const int dummy_select[1] = {0};
        stgsen_(&ijob, &wantq, &wantz, dummy_select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m,
                &pl, &pr, dif, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "stgsen_: n=0 returns info=0");
        ASSERT_EQ_INT(m, 0, "stgsen_: n=0 returns m=0");
        ASSERT_EQ_FLT(1.0F, pl, 1.0e-6F, "stgsen_: n=0 sets pl=1");
        ASSERT_EQ_FLT(1.0F, pr, 1.0e-6F, "stgsen_: n=0 sets pr=1");
        ASSERT_EQ_FLT(0.0F, dif[0], 0.0F, "stgsen_: n=0 sets dif[0]=0");
        ASSERT_EQ_FLT(0.0F, dif[1], 0.0F, "stgsen_: n=0 sets dif[1]=0");
    }
}

static void test_stgsen_workspace_query_and_selected_spectrum(void) {
    TEST_SUITE("stgsen_ spectrum extraction");
    TEST_CASE("2x2 diagonal form -> exact workspace query, selected count, alpha/beta, pl/pr");
    {
        const int ijob = 1;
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
        ASSERT_EQ_INT(24, opt_lwork, "stgsen_: IJOB=1 query returns the documented real workspace size");
        ASSERT_EQ_INT(8, opt_liwork, "stgsen_: IJOB=1 query returns the documented integer workspace size");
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
        ASSERT_EQ_INT(info, 0, "stgsen_: 2x2 case returns info=0");
        ASSERT_EQ_INT(m, 1, "stgsen_: select=[1,0] gives m=1 selected eigenvalue");
        ASSERT_EQ_FLT(2.0F, alphar[0], 1.0e-6F, "stgsen_: alphar[0] copies S(1,1)");
        ASSERT_EQ_FLT(3.0F, alphar[1], 1.0e-6F, "stgsen_: alphar[1] copies S(2,2)");
        ASSERT_EQ_FLT(0.0F, alphai[0], 1.0e-6F, "stgsen_: alphai[0] is zero for 1x1 block");
        ASSERT_EQ_FLT(0.0F, alphai[1], 1.0e-6F, "stgsen_: alphai[1] is zero for 1x1 block");
        ASSERT_EQ_FLT(1.0F, beta[0], 1.0e-6F, "stgsen_: beta[0] copies T(1,1)");
        ASSERT_EQ_FLT(1.0F, beta[1], 1.0e-6F, "stgsen_: beta[1] copies T(2,2)");
        ASSERT_EQ_FLT(1.0F, pl, 1.0e-6F, "stgsen_: pl is exact when the selected block is already leading");
        ASSERT_EQ_FLT(1.0F, pr, 1.0e-6F, "stgsen_: pr is exact when the selected block is already leading");
        ASSERT_EQ_FLT(dif[0], 1.0F, 1.0e-6F, "stgsen_: partial selection sets dif[0]=1");
        ASSERT_EQ_FLT(dif[1], 1.0F, 1.0e-6F, "stgsen_: partial selection sets dif[1]=1");
    }
}

static void test_stgsen_all_selected_exact_dif_norm(void) {
    TEST_SUITE("stgsen_ full-cluster condition estimates");
    TEST_CASE("All eigenvalues selected -> DIF equals the Frobenius norm of [S,T]");
    {
        const int ijob = 4;
        const int wantq = 0;
        const int wantz = 0;
        const int select[2] = {1, 1};
        const int n = 2;
        const int lds = 2;
        const int ldt = 2;
        const int ldq = 1;
        const int ldz = 1;
        float s[4] = {2.0F, 0.0F, 0.0F, 3.0F};
        float t[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float alphar[2];
        float alphai[2];
        float beta[2];
        float q[1] = {0.0F};
        float z[1] = {0.0F};
        int m = -1;
        float pl = -1.0F;
        float pr = -1.0F;
        float dif[2] = {-1.0F, -1.0F};
        const int lwork = -1;
        const int liwork = -1;
        int info = 0;
        float work_q[1];
        int iwork_q[1];

        stgsen_(&ijob, &wantq, &wantz, select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl,
                &pr, dif, work_q, &lwork, iwork_q, &liwork, &info);

        int opt_lwork = (int)work_q[0];
        int opt_liwork = iwork_q[0];
        float *work = (float *)malloc((size_t)opt_lwork * sizeof(float));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        float s2[4] = {2.0F, 0.0F, 0.0F, 3.0F};
        float t2[4] = {1.0F, 0.0F, 0.0F, 1.0F};

        stgsen_(&ijob, &wantq, &wantz, select, &n, s2, &lds, t2, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl,
                &pr, dif, work, &opt_lwork, iwork, &opt_liwork, &info);

        free(work);
        free(iwork);

        ASSERT_EQ_INT(0, info, "stgsen_: all-selected case returns info=0");
        ASSERT_EQ_INT(2, m, "stgsen_: all-selected case reports m=n");
        ASSERT_EQ_FLT(1.0F, pl, 1.0e-6F, "stgsen_: all-selected case sets pl=1");
        ASSERT_EQ_FLT(1.0F, pr, 1.0e-6F, "stgsen_: all-selected case sets pr=1");
        ASSERT_EQ_FLT(3.8729835F, dif[0], 1.0e-6F, "stgsen_: all-selected case returns exact Frobenius norm in dif[0]");
        ASSERT_EQ_FLT(3.8729835F, dif[1], 1.0e-6F, "stgsen_: all-selected case returns exact Frobenius norm in dif[1]");
    }
}

int main(void) {
    srand(42);
    test_stgsen_input_validation();
    test_stgsen_n_zero();
    test_stgsen_workspace_query_and_selected_spectrum();
    test_stgsen_all_selected_exact_dif_norm();
    print_test_summary("stgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
