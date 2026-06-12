/* Test for dtgsen_ - reorder generalized real Schur form (double) */
#include "../test_common.h"
#include <stdlib.h>

extern void dtgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, double *s,
                    const int *lds, double *t, const int *ldt, double *alphar, double *alphai, double *beta, double *q,
                    const int *ldq, double *z, const int *ldz, int *m, double *pl, double *pr, double *dif,
                    double *work, const int *lwork, int *iwork, const int *liwork, int *info);

static void test_dtgsen_input_validation(void) {
    TEST_SUITE("dtgsen_ input validation");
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
        double s[1] = {1.0};
        double t[1] = {1.0};
        double alphar[1];
        double alphai[1];
        double beta[1];
        double q[1];
        double z[1];
        int m = 0;
        double pl = 0.0;
        double pr = 0.0;
        double dif[2];
        double work_q[1];
        int iwork_q[1];
        const int lwork = -1;
        const int liwork = -1;
        int info = 0;
        dtgsen_(&ijob, &wantq, &wantz, sel, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl, &pr,
                dif, work_q, &lwork, iwork_q, &liwork, &info);
        ASSERT_TRUE(info < 0, "dtgsen_: n=-1 gives info < 0");
    }
}

static void test_dtgsen_n_zero(void) {
    TEST_SUITE("dtgsen_ n=0 trivial case");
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
        double s[1] = {0.0};
        double t[1] = {0.0};
        double alphar[1];
        double alphai[1];
        double beta[1];
        double q[1];
        double z[1];
        int m = -1;
        double pl = 0.0;
        double pr = 0.0;
        double dif[2];
        double work[16];
        int iwork[6];
        const int lwork = 16;
        const int liwork = 6;
        int info = 0;
        const int dummy_select[1] = {0};
        dtgsen_(&ijob, &wantq, &wantz, dummy_select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m,
                &pl, &pr, dif, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dtgsen_: n=0 returns info=0");
        ASSERT_EQ_INT(m, 0, "dtgsen_: n=0 returns m=0");
        ASSERT_EQ_DBL(1.0, pl, 1.0e-12, "dtgsen_: n=0 sets pl=1");
        ASSERT_EQ_DBL(1.0, pr, 1.0e-12, "dtgsen_: n=0 sets pr=1");
        ASSERT_EQ_DBL(0.0, dif[0], 0.0, "dtgsen_: n=0 sets dif[0]=0");
        ASSERT_EQ_DBL(0.0, dif[1], 0.0, "dtgsen_: n=0 sets dif[1]=0");
    }
}

static void test_dtgsen_workspace_query_and_selected_spectrum(void) {
    TEST_SUITE("dtgsen_ spectrum extraction");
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
        double s[4] = {2.0, 0.0, 0.0, 3.0};
        double t[4] = {1.0, 0.0, 0.0, 1.0};
        double alphar[2];
        double alphai[2];
        double beta[2];
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double z[4] = {1.0, 0.0, 0.0, 1.0};
        int m = -1;
        double pl = 0.0;
        double pr = 0.0;
        double dif[2];
        const int lwork = -1;
        const int liwork = -1;
        int info = 0;
        double work_q[1];
        int iwork_q[1];
        dtgsen_(&ijob, &wantq, &wantz, select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl,
                &pr, dif, work_q, &lwork, iwork_q, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dtgsen_: workspace query returns info=0");
        int opt_lwork = (int)work_q[0];
        int opt_liwork = iwork_q[0];
        ASSERT_EQ_INT(24, opt_lwork, "dtgsen_: IJOB=1 query returns the documented real workspace size");
        ASSERT_EQ_INT(8, opt_liwork, "dtgsen_: IJOB=1 query returns the documented integer workspace size");
        double *work = (double *)malloc((size_t)opt_lwork * sizeof(double));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        double s2[4] = {2.0, 0.0, 0.0, 3.0};
        double t2[4] = {1.0, 0.0, 0.0, 1.0};
        double q2[4] = {1.0, 0.0, 0.0, 1.0};
        double z2[4] = {1.0, 0.0, 0.0, 1.0};
        m = -1;
        dtgsen_(&ijob, &wantq, &wantz, select, &n, s2, &lds, t2, &ldt, alphar, alphai, beta, q2, &ldq, z2, &ldz, &m,
                &pl, &pr, dif, work, &opt_lwork, iwork, &opt_liwork, &info);
        free(work);
        free(iwork);
        ASSERT_EQ_INT(info, 0, "dtgsen_: 2x2 case returns info=0");
        ASSERT_EQ_INT(m, 1, "dtgsen_: select=[1,0] gives m=1 selected eigenvalue");
        ASSERT_EQ_DBL(2.0, alphar[0], 1.0e-12, "dtgsen_: alphar[0] copies S(1,1)");
        ASSERT_EQ_DBL(3.0, alphar[1], 1.0e-12, "dtgsen_: alphar[1] copies S(2,2)");
        ASSERT_EQ_DBL(0.0, alphai[0], 1.0e-12, "dtgsen_: alphai[0] is zero for 1x1 block");
        ASSERT_EQ_DBL(0.0, alphai[1], 1.0e-12, "dtgsen_: alphai[1] is zero for 1x1 block");
        ASSERT_EQ_DBL(1.0, beta[0], 1.0e-12, "dtgsen_: beta[0] copies T(1,1)");
        ASSERT_EQ_DBL(1.0, beta[1], 1.0e-12, "dtgsen_: beta[1] copies T(2,2)");
        ASSERT_EQ_DBL(1.0, pl, 1.0e-12, "dtgsen_: pl is exact when the selected block is already leading");
        ASSERT_EQ_DBL(1.0, pr, 1.0e-12, "dtgsen_: pr is exact when the selected block is already leading");
        ASSERT_EQ_DBL(dif[0], 1.0, 1.0e-12, "dtgsen_: partial selection sets dif[0]=1");
        ASSERT_EQ_DBL(dif[1], 1.0, 1.0e-12, "dtgsen_: partial selection sets dif[1]=1");
    }
}

static void test_dtgsen_all_selected_exact_dif_norm(void) {
    TEST_SUITE("dtgsen_ full-cluster condition estimates");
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
        double s[4] = {2.0, 0.0, 0.0, 3.0};
        double t[4] = {1.0, 0.0, 0.0, 1.0};
        double alphar[2];
        double alphai[2];
        double beta[2];
        double q[1] = {0.0};
        double z[1] = {0.0};
        int m = -1;
        double pl = -1.0;
        double pr = -1.0;
        double dif[2] = {-1.0, -1.0};
        const int lwork = -1;
        const int liwork = -1;
        int info = 0;
        double work_q[1];
        int iwork_q[1];

        dtgsen_(&ijob, &wantq, &wantz, select, &n, s, &lds, t, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl,
                &pr, dif, work_q, &lwork, iwork_q, &liwork, &info);

        int opt_lwork = (int)work_q[0];
        int opt_liwork = iwork_q[0];
        double *work = (double *)malloc((size_t)opt_lwork * sizeof(double));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        double s2[4] = {2.0, 0.0, 0.0, 3.0};
        double t2[4] = {1.0, 0.0, 0.0, 1.0};

        dtgsen_(&ijob, &wantq, &wantz, select, &n, s2, &lds, t2, &ldt, alphar, alphai, beta, q, &ldq, z, &ldz, &m, &pl,
                &pr, dif, work, &opt_lwork, iwork, &opt_liwork, &info);

        free(work);
        free(iwork);

        ASSERT_EQ_INT(0, info, "dtgsen_: all-selected case returns info=0");
        ASSERT_EQ_INT(2, m, "dtgsen_: all-selected case reports m=n");
        ASSERT_EQ_DBL(1.0, pl, 1.0e-12, "dtgsen_: all-selected case sets pl=1");
        ASSERT_EQ_DBL(1.0, pr, 1.0e-12, "dtgsen_: all-selected case sets pr=1");
        ASSERT_EQ_DBL(3.872983346207417, dif[0], 1.0e-12,
                      "dtgsen_: all-selected case returns exact Frobenius norm in dif[0]");
        ASSERT_EQ_DBL(3.872983346207417, dif[1], 1.0e-12,
                      "dtgsen_: all-selected case returns exact Frobenius norm in dif[1]");
    }
}

int main(void) {
    srand(42);
    test_dtgsen_input_validation();
    test_dtgsen_n_zero();
    test_dtgsen_workspace_query_and_selected_spectrum();
    test_dtgsen_all_selected_exact_dif_norm();
    print_test_summary("dtgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
