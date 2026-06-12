#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef int (*dgeesx_sel_t)(double *, double *);

static int select_positive_real_d(double *wr, double *wi) {
    (void)wi;
    return *wr > 0.0;
}

static void test_dgeesx_basic(void) {
    TEST_SUITE("dgeesx_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvs = 'N';
        char sort = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = -1;
        int liwork = -1;
        int info = -1;
        int iwork[1] = {0};
        int bwork[1] = {0};
        double a[1] = {2.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv, work, &lwork, iwork,
                &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "dgeesx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dgeesx_ reports workspace");
        ASSERT_TRUE(iwork[0] >= 1, "dgeesx_ reports integer workspace");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvs = 'N';
        char sort = 'S';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = 4;
        int liwork = 1;
        int info = -1;
        int iwork[1] = {0};
        int bwork[1] = {0};
        double a[1] = {2.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[4] = {0.0};

        dgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv, work, &lwork, iwork,
                &liwork, bwork, &info);

        ASSERT_EQ_INT(-3, info, "dgeesx_ rejects sorting without a select callback");
    }

    TEST_CASE("Condition estimates require sorting");
    {
        char jobvs = 'N';
        char sort = 'N';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = 4;
        int liwork = 1;
        int info = -1;
        int iwork[1] = {0};
        int bwork[1] = {0};
        double a[1] = {2.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[4] = {0.0};

        dgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv, work, &lwork, iwork,
                &liwork, bwork, &info);

        ASSERT_EQ_INT(-4, info, "dgeesx_ rejects condition estimates when sorting is disabled");
    }

    TEST_CASE("1x1 Schur fallback");
    {
        char jobvs = 'V';
        char sort = 'S';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 4;
        int liwork = 1;
        int info = -1;
        int iwork[1] = {0};
        int bwork[1] = {0};
        double a[1] = {3.0};
        double wr[1] = {0.0};
        double wi[1] = {1.0};
        double vs[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dgeesx_(&jobvs, &sort, select_positive_real_d, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv,
                work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "dgeesx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, sdim, "dgeesx_ counts selected eigenvalues");
        ASSERT_EQ_DBL(wr[0], 3.0, 1.0E-12, "dgeesx_ returns eigenvalue real part");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0E-12, "dgeesx_ returns eigenvalue imaginary part");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0E-12, "dgeesx_ stores Schur form in A");
        ASSERT_EQ_DBL(vs[0], 1.0, 1.0E-12, "dgeesx_ returns identity Schur vectors");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "dgeesx_ sets reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "dgeesx_ sets invariant-subspace estimate");
    }
}

int main(void) {
    srand(42);
    test_dgeesx_basic();
    print_test_summary("dgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
