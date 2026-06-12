#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_sggevx_basic(void) {
    TEST_SUITE("sggevx_ basic");

    TEST_CASE("Workspace query");
    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 1;
        int ihi = 1;
        int lwork = -1;
        int info = 0;
        int iwork[1] = {0};
        int bwork[1] = {0};
        float a[1] = {0.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float abnrm = 0.0F;
        float bbnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[2] = {0.0F};

        sggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo,
                &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggevx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sggevx_ reports workspace");
    }

    TEST_CASE("Invalid sense is rejected");
    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'X';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = 8;
        int info = -1;
        int iwork[1] = {0};
        int bwork[1] = {0};
        float a[1] = {2.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float abnrm = 0.0F;
        float bbnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[8] = {0.0F};

        sggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo,
                &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(-4, info, "sggevx_ rejects invalid sense");
    }

    TEST_CASE("1x1 generalized eigen fallback");
    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = 8;
        int info = -1;
        int iwork[1] = {0};
        int bwork[1] = {0};
        float a[1] = {6.0F};
        float b[1] = {2.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {1.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float abnrm = 0.0F;
        float bbnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[8] = {0.0F};

        sggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo,
                &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, ilo, "sggevx_ sets ilo");
        ASSERT_EQ_INT(1, ihi, "sggevx_ sets ihi");
        ASSERT_EQ_FLT(alphar[0], 6.0F, 1.0E-6F, "sggevx_ returns generalized alpha");
        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0E-6F, "sggevx_ returns zero imaginary part for 1x1 real pair");
        ASSERT_EQ_FLT(beta[0], 2.0F, 1.0E-6F, "sggevx_ returns generalized beta");
        ASSERT_EQ_FLT(vl[0], 1.0F, 1.0E-6F, "sggevx_ returns left identity eigenvector");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0E-6F, "sggevx_ returns right identity eigenvector");
        ASSERT_EQ_FLT(lscale[0], 1.0F, 1.0E-6F, "sggevx_ sets left scale");
        ASSERT_EQ_FLT(rscale[0], 1.0F, 1.0E-6F, "sggevx_ sets right scale");
        ASSERT_EQ_FLT(abnrm, 6.0F, 1.0E-6F, "sggevx_ reports A norm");
        ASSERT_EQ_FLT(bbnrm, 2.0F, 1.0E-6F, "sggevx_ reports B norm");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "sggevx_ sets reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "sggevx_ sets eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_sggevx_basic();
    print_test_summary("sggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
