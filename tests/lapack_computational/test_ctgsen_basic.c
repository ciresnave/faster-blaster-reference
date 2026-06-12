/* Deterministic tests for ctgsen_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_ctgsen_n_zero(void) {
    TEST_SUITE("ctgsen_ n=0 trivial case");
    TEST_CASE("n=0 -> m=0, info=0, pl=pr=1, dif=0");
    {
        int ijob = 4;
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
        ASSERT_EQ_FLT(1.0F, pl, 1.0e-6F, "ctgsen_: n=0 sets pl=1");
        ASSERT_EQ_FLT(1.0F, pr, 1.0e-6F, "ctgsen_: n=0 sets pr=1");
        ASSERT_EQ_FLT(0.0F, dif[0], 0.0F, "ctgsen_: n=0 sets dif[0]=0");
        ASSERT_EQ_FLT(0.0F, dif[1], 0.0F, "ctgsen_: n=0 sets dif[1]=0");
    }
}

static void test_ctgsen_workspace_query_and_selected_spectrum(void) {
    TEST_SUITE("ctgsen_ spectrum extraction");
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
        ASSERT_EQ_INT(2, opt_lwork, "ctgsen_: IJOB=1 query returns the documented complex workspace size");
        ASSERT_EQ_INT(4, opt_liwork, "ctgsen_: IJOB=1 query returns the documented integer workspace size");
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
        ASSERT_EQ_INT(info, 0, "ctgsen_: 2x2 case returns info=0");
        ASSERT_EQ_INT(m, 1, "ctgsen_: select=[1,0] gives m=1 selected eigenvalue");
        ASSERT_EQ_FLT(2.0F, crealf(alpha[0]), 1.0e-6F, "ctgsen_: alpha[0] copies A(1,1) real part");
        ASSERT_EQ_FLT(3.0F, crealf(alpha[1]), 1.0e-6F, "ctgsen_: alpha[1] copies A(2,2) real part");
        ASSERT_EQ_FLT(0.0F, cimagf(alpha[0]), 1.0e-6F, "ctgsen_: alpha[0] imag part remains zero");
        ASSERT_EQ_FLT(0.0F, cimagf(alpha[1]), 1.0e-6F, "ctgsen_: alpha[1] imag part remains zero");
        ASSERT_EQ_FLT(1.0F, beta[0], 1.0e-6F, "ctgsen_: beta[0] copies real B(1,1)");
        ASSERT_EQ_FLT(1.0F, beta[1], 1.0e-6F, "ctgsen_: beta[1] copies real B(2,2)");
        ASSERT_EQ_FLT(1.0F, pl, 1.0e-6F, "ctgsen_: pl is exact when the selected block is already leading");
        ASSERT_EQ_FLT(1.0F, pr, 1.0e-6F, "ctgsen_: pr is exact when the selected block is already leading");
        ASSERT_EQ_FLT(dif[0], 1.0F, 1.0e-6F, "ctgsen_: partial selection sets dif[0]=1");
        ASSERT_EQ_FLT(dif[1], 1.0F, 1.0e-6F, "ctgsen_: partial selection sets dif[1]=1");
    }
}

static void test_ctgsen_all_selected_exact_dif_norm(void) {
    TEST_SUITE("ctgsen_ full-cluster condition estimates");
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
        float _Complex a[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float _Complex b[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float _Complex alpha[2];
        float beta[2];
        float _Complex q[1] = {0.0f};
        float _Complex z_m[1] = {0.0f};
        int m = -1;
        float pl = -1.0f;
        float pr = -1.0f;
        float dif[2] = {-1.0f, -1.0f};
        int lwork = -1;
        int liwork = -1;
        int info = 0;
        float _Complex work_q[1];
        int iwork_q[1];

        ctgsen_(&ijob, &wantq, &wantz, select, &n, a, &lda, b, &ldb, alpha, beta, q, &ldq, z_m, &ldz, &m, &pl, &pr, dif,
                work_q, &lwork, iwork_q, &liwork, &info);

        int opt_lwork = (int)((float *)work_q)[0];
        int opt_liwork = iwork_q[0];
        float _Complex *work = (float _Complex *)malloc((size_t)opt_lwork * sizeof(float _Complex));
        int *iwork = (int *)malloc((size_t)opt_liwork * sizeof(int));
        float _Complex a2[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float _Complex b2[4] = {1.0f, 0.0f, 0.0f, 1.0f};

        ctgsen_(&ijob, &wantq, &wantz, select, &n, a2, &lda, b2, &ldb, alpha, beta, q, &ldq, z_m, &ldz, &m, &pl, &pr,
                dif, work, &opt_lwork, iwork, &opt_liwork, &info);

        free(work);
        free(iwork);

        ASSERT_EQ_INT(0, info, "ctgsen_: all-selected case returns info=0");
        ASSERT_EQ_INT(2, m, "ctgsen_: all-selected case reports m=n");
        ASSERT_EQ_FLT(1.0F, pl, 1.0e-6F, "ctgsen_: all-selected case sets pl=1");
        ASSERT_EQ_FLT(1.0F, pr, 1.0e-6F, "ctgsen_: all-selected case sets pr=1");
        ASSERT_EQ_FLT(3.8729835F, dif[0], 1.0e-6F, "ctgsen_: all-selected case returns exact Frobenius norm in dif[0]");
        ASSERT_EQ_FLT(3.8729835F, dif[1], 1.0e-6F, "ctgsen_: all-selected case returns exact Frobenius norm in dif[1]");
    }
}

int main(void) {
    srand(42);
    test_ctgsen_n_zero();
    test_ctgsen_workspace_query_and_selected_spectrum();
    test_ctgsen_all_selected_exact_dif_norm();
    print_test_summary("ctgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
