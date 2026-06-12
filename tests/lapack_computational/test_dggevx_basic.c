#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dggevx_basic(void) {
    TEST_SUITE("dggevx_ basic");

    TEST_CASE("Workspace query");
    {
        char balanc = 'N', jobvl = 'N', jobvr = 'N', sense = 'N';
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, ilo = 1, ihi = 1, lwork = -1, info = 0;
        int iwork[1] = {0}, bwork[1] = {0};
        double a[1] = {0}, b[1] = {1}, alphar[1] = {0}, alphai[1] = {0}, beta[1] = {0};
        double vl[1] = {0}, vr[1] = {0}, lscale[1] = {0}, rscale[1] = {0};
        double abnrm = 0, bbnrm = 0, rconde[1] = {0}, rcondv[1] = {0}, work[2] = {0};
        dggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb,
                alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo, &ihi,
                lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "dggevx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dggevx_ reports workspace");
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
        double a[1] = {6.0};
        double b[1] = {2.0};
        double alphar[1] = {0.0};
        double alphai[1] = {1.0};
        double beta[1] = {0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double abnrm = 0.0;
        double bbnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[8] = {0.0};

        dggevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, &ilo,
                &ihi, lscale, rscale, &abnrm, &bbnrm, rconde, rcondv, work, &lwork, iwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "dggevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, ilo, "dggevx_ sets ilo");
        ASSERT_EQ_INT(1, ihi, "dggevx_ sets ihi");
        ASSERT_EQ_DBL(alphar[0], 6.0, 1.0E-12, "dggevx_ returns generalized alpha");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0E-12, "dggevx_ returns zero imaginary part for 1x1 real pair");
        ASSERT_EQ_DBL(beta[0], 2.0, 1.0E-12, "dggevx_ returns generalized beta");
        ASSERT_EQ_DBL(vl[0], 1.0, 1.0E-12, "dggevx_ returns left identity eigenvector");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0E-12, "dggevx_ returns right identity eigenvector");
        ASSERT_EQ_DBL(lscale[0], 1.0, 1.0E-12, "dggevx_ sets left scale");
        ASSERT_EQ_DBL(rscale[0], 1.0, 1.0E-12, "dggevx_ sets right scale");
        ASSERT_EQ_DBL(abnrm, 6.0, 1.0E-12, "dggevx_ reports A norm");
        ASSERT_EQ_DBL(bbnrm, 2.0, 1.0E-12, "dggevx_ reports B norm");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "dggevx_ sets reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "dggevx_ sets eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_dggevx_basic();
    print_test_summary("dggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
