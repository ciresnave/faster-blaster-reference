/* Deterministic tests for ztgsen_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_ztgsen_n_zero(void) {
    TEST_SUITE("ztgsen_ n=0 trivial case");
    TEST_CASE("n=0 -> m=0, info=0, pl=pr=1, dif=0");
    {
        int ijob = 4;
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
        ASSERT_EQ_DBL(1.0, pl, 1.0e-12, "ztgsen_: n=0 sets pl=1");
        ASSERT_EQ_DBL(1.0, pr, 1.0e-12, "ztgsen_: n=0 sets pr=1");
        ASSERT_EQ_DBL(0.0, dif[0], 0.0, "ztgsen_: n=0 sets dif[0]=0");
        ASSERT_EQ_DBL(0.0, dif[1], 0.0, "ztgsen_: n=0 sets dif[1]=0");
    }
}

static void test_ztgsen_workspace_query_and_selected_spectrum(void) {
    TEST_SUITE("ztgsen_ spectrum extraction");
    TEST_CASE("2x2 diagonal form -> exact workspace query, selected count, alpha/beta, pl/pr");
    {
        int ijob = 1;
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
        ASSERT_EQ_INT(2, opt_lwork, "ztgsen_: IJOB=1 query returns the documented complex workspace size");
        ASSERT_EQ_INT(4, opt_liwork, "ztgsen_: IJOB=1 query returns the documented integer workspace size");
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
        ASSERT_EQ_INT(info, 0, "ztgsen_: 2x2 case returns info=0");
        ASSERT_EQ_INT(m, 1, "ztgsen_: select=[1,0] gives m=1 selected eigenvalue");
        ASSERT_EQ_DBL(2.0, creal(alpha[0]), 1.0e-12, "ztgsen_: alpha[0] copies A(1,1) real part");
        ASSERT_EQ_DBL(3.0, creal(alpha[1]), 1.0e-12, "ztgsen_: alpha[1] copies A(2,2) real part");
        ASSERT_EQ_DBL(0.0, cimag(alpha[0]), 1.0e-12, "ztgsen_: alpha[0] imag part remains zero");
        ASSERT_EQ_DBL(0.0, cimag(alpha[1]), 1.0e-12, "ztgsen_: alpha[1] imag part remains zero");
        ASSERT_EQ_DBL(1.0, beta[0], 1.0e-12, "ztgsen_: beta[0] copies real B(1,1)");
        ASSERT_EQ_DBL(1.0, beta[1], 1.0e-12, "ztgsen_: beta[1] copies real B(2,2)");
        ASSERT_EQ_DBL(1.0, pl, 1.0e-12, "ztgsen_: pl is exact when the selected block is already leading");
        ASSERT_EQ_DBL(1.0, pr, 1.0e-12, "ztgsen_: pr is exact when the selected block is already leading");
        ASSERT_EQ_DBL(dif[0], 1.0, 1.0e-12, "ztgsen_: partial selection sets dif[0]=1");
        ASSERT_EQ_DBL(dif[1], 1.0, 1.0e-12, "ztgsen_: partial selection sets dif[1]=1");
    }
}

static void test_ztgsen_all_selected_exact_dif_norm(void) {
    TEST_SUITE("ztgsen_ full-cluster condition estimates");
    TEST_CASE("All eigenvalues selected -> DIF equals the Frobenius norm of [A,B]");
    {
        int ijob = 4;
        int wantq = 0;
        int wantz = 0;
        const int select[2] = {1, 1};
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldq = 1;
        int ldz = 1;
        double _Complex a[4] = {2.0, 0.0, 0.0, 3.0};
        double _Complex b[4] = {1.0, 0.0, 0.0, 1.0};
        double _Complex alpha[2];
        double beta[2];
        double _Complex q[1] = {0.0};
        double _Complex z_m[1] = {0.0};
        int m = -1;
        double pl = -1.0;
        double pr = -1.0;
        double dif[2] = {-1.0, -1.0};
        int lwork = -1;
        int liwork = -1;
        int info = 0;
        double _Complex work_q[1];
        int iwork_q[1];

        ztgsen_(&ijob, &wantq, &wantz, select, &n, a, &lda, b, &ldb, alpha, beta, q, &ldq, z_m, &ldz, &m, &pl, &pr, dif,
                work_q, &lwork, iwork_q, &liwork, &info);

        int opt_lwork = (int)((double *)work_q)[0];
        int opt_liwork = iwork_q[0];
        double _Complex *work = (double _Complex *)malloc((size_t)opt_lwork * sizeof(double _Complex));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        double _Complex a2[4] = {2.0, 0.0, 0.0, 3.0};
        double _Complex b2[4] = {1.0, 0.0, 0.0, 1.0};

        ztgsen_(&ijob, &wantq, &wantz, select, &n, a2, &lda, b2, &ldb, alpha, beta, q, &ldq, z_m, &ldz, &m, &pl, &pr,
                dif, work, &opt_lwork, iwork, &opt_liwork, &info);

        free(work);
        free(iwork);

        ASSERT_EQ_INT(0, info, "ztgsen_: all-selected case returns info=0");
        ASSERT_EQ_INT(2, m, "ztgsen_: all-selected case reports m=n");
        ASSERT_EQ_DBL(1.0, pl, 1.0e-12, "ztgsen_: all-selected case sets pl=1");
        ASSERT_EQ_DBL(1.0, pr, 1.0e-12, "ztgsen_: all-selected case sets pr=1");
        ASSERT_EQ_DBL(3.872983346207417, dif[0], 1.0e-12,
                      "ztgsen_: all-selected case returns exact Frobenius norm in dif[0]");
        ASSERT_EQ_DBL(3.872983346207417, dif[1], 1.0e-12,
                      "ztgsen_: all-selected case returns exact Frobenius norm in dif[1]");
    }
}

int main(void) {
    srand(42);
    test_ztgsen_n_zero();
    test_ztgsen_workspace_query_and_selected_spectrum();
    test_ztgsen_all_selected_exact_dif_norm();
    print_test_summary("ztgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
