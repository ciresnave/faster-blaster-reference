#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef int (*sgeesx_sel_t)(float *, float *);

static int select_positive_real(float *wr, float *wi) {
    (void)wi;
    return *wr > 0.0F;
}

static void test_sgeesx_basic(void) {
    TEST_SUITE("sgeesx_ basic");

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
        float a[1] = {2.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv, work, &lwork, iwork,
                &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sgeesx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sgeesx_ reports workspace");
        ASSERT_TRUE(iwork[0] >= 1, "sgeesx_ reports integer workspace");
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
        float a[1] = {2.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[4] = {0.0F};

        sgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv, work, &lwork, iwork,
                &liwork, bwork, &info);

        ASSERT_EQ_INT(-3, info, "sgeesx_ rejects sorting without a select callback");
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
        float a[1] = {2.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[4] = {0.0F};

        sgeesx_(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv, work, &lwork, iwork,
                &liwork, bwork, &info);

        ASSERT_EQ_INT(-4, info, "sgeesx_ rejects condition estimates when sorting is disabled");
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
        float a[1] = {3.0F};
        float wr[1] = {0.0F};
        float wi[1] = {1.0F};
        float vs[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sgeesx_(&jobvs, &sort, select_positive_real, &sense, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, rconde, rcondv,
                work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sgeesx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, sdim, "sgeesx_ counts selected eigenvalues");
        ASSERT_EQ_FLT(wr[0], 3.0F, 1.0E-6F, "sgeesx_ returns eigenvalue real part");
        ASSERT_EQ_FLT(wi[0], 0.0F, 1.0E-6F, "sgeesx_ returns eigenvalue imaginary part");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0E-6F, "sgeesx_ stores Schur form in A");
        ASSERT_EQ_FLT(vs[0], 1.0F, 1.0E-6F, "sgeesx_ returns identity Schur vectors");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "sgeesx_ sets reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "sgeesx_ sets invariant-subspace estimate");
    }
}

int main(void) {
    srand(42);
    test_sgeesx_basic();
    print_test_summary("sgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
