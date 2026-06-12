#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

static void test_dgeevx_basic(void) {
    TEST_SUITE("dgeevx_ basic");

    TEST_CASE("Workspace query");
    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = -1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {2.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double scale[1] = {0.0};
        double abnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "dgeevx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dgeevx_ reports workspace");
    }

    TEST_CASE("Condition estimates require both eigenvector sets");
    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'V';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = 4;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {2.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double scale[1] = {0.0};
        double abnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[4] = {0.0};

        dgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(-4, info, "dgeevx_ rejects condition-estimate requests without both eigenvector sets");
    }

    TEST_CASE("1x1 expert fallback");
    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = 4;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {5.0};
        double wr[1] = {0.0};
        double wi[1] = {1.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double scale[1] = {0.0};
        double abnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "dgeevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, ilo, "dgeevx_ sets ilo");
        ASSERT_EQ_INT(1, ihi, "dgeevx_ sets ihi");
        ASSERT_EQ_DBL(wr[0], 5.0, 1.0E-12, "dgeevx_ returns eigenvalue real part");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0E-12, "dgeevx_ returns eigenvalue imaginary part");
        ASSERT_EQ_DBL(vl[0], 1.0, 1.0E-12, "dgeevx_ returns left identity eigenvector");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0E-12, "dgeevx_ returns right identity eigenvector");
        ASSERT_EQ_DBL(scale[0], 1.0, 1.0E-12, "dgeevx_ sets balancing scale");
        ASSERT_EQ_DBL(abnrm, 5.0, 1.0E-12, "dgeevx_ reports matrix norm");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "dgeevx_ sets reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "dgeevx_ sets eigenvector condition estimate");
    }

    TEST_CASE("2x2 diagonal matrix");
    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'B';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int ilo = 0;
        int ihi = 0;
        int lwork = 8;
        int info = -1;
        int iwork[2] = {0, 0};
        double a[4] = {2.0, 0.0, 0.0, 5.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double vl[4] = {0.0, 0.0, 0.0, 0.0};
        double vr[4] = {0.0, 0.0, 0.0, 0.0};
        double scale[2] = {0.0, 0.0};
        double abnrm = 0.0;
        double rconde[2] = {0.0, 0.0};
        double rcondv[2] = {0.0, 0.0};
        double work[8] = {0.0};

        dgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "dgeevx_ 2x2 diagonal case succeeds");
        ASSERT_EQ_INT(1, ilo, "dgeevx_ sets ilo for 2x2 case");
        ASSERT_EQ_INT(2, ihi, "dgeevx_ sets ihi for 2x2 case");
        ASSERT_TRUE(((fabs(wr[0] - 2.0) <= 1.0E-12 && fabs(wr[1] - 5.0) <= 1.0E-12) ||
                     (fabs(wr[0] - 5.0) <= 1.0E-12 && fabs(wr[1] - 2.0) <= 1.0E-12)),
                    "dgeevx_ returns diagonal eigenvalues");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0E-12, "dgeevx_ returns zero imaginary part for first eigenvalue");
        ASSERT_EQ_DBL(wi[1], 0.0, 1.0E-12, "dgeevx_ returns zero imaginary part for second eigenvalue");
        ASSERT_EQ_DBL(vl[0], 1.0, 1.0E-12, "dgeevx_ returns left identity basis entry (0,0)");
        ASSERT_EQ_DBL(vl[1], 0.0, 1.0E-12, "dgeevx_ returns left identity basis entry (1,0)");
        ASSERT_EQ_DBL(vl[2], 0.0, 1.0E-12, "dgeevx_ returns left identity basis entry (0,1)");
        ASSERT_EQ_DBL(vl[3], 1.0, 1.0E-12, "dgeevx_ returns left identity basis entry (1,1)");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0E-12, "dgeevx_ returns right identity basis entry (0,0)");
        ASSERT_EQ_DBL(vr[1], 0.0, 1.0E-12, "dgeevx_ returns right identity basis entry (1,0)");
        ASSERT_EQ_DBL(vr[2], 0.0, 1.0E-12, "dgeevx_ returns right identity basis entry (0,1)");
        ASSERT_EQ_DBL(vr[3], 1.0, 1.0E-12, "dgeevx_ returns right identity basis entry (1,1)");
        ASSERT_EQ_DBL(scale[0], 1.0, 1.0E-12, "dgeevx_ sets first balancing scale");
        ASSERT_EQ_DBL(scale[1], 1.0, 1.0E-12, "dgeevx_ sets second balancing scale");
        ASSERT_EQ_DBL(abnrm, 5.0, 1.0E-12, "dgeevx_ reports 2x2 matrix one-norm");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "dgeevx_ sets first reciprocal condition estimate");
        ASSERT_EQ_DBL(rconde[1], 1.0, 1.0E-12, "dgeevx_ sets second reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "dgeevx_ sets first eigenvector condition estimate");
        ASSERT_EQ_DBL(rcondv[1], 1.0, 1.0E-12, "dgeevx_ sets second eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_dgeevx_basic();
    print_test_summary("dgeevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
