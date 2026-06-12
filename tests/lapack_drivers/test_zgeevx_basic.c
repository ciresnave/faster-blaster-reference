#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

static void test_zgeevx_basic(void) {
    TEST_SUITE("zgeevx_ basic");

    TEST_CASE("Workspace query");
    {
        const char balanc = 'N';
        const char jobvl = 'N';
        const char jobvr = 'N';
        const char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = -1;
        int info = -1;
        double _Complex a[1] = {2.0};
        double _Complex w[1] = {0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double scale[1] = {0.0};
        double abnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[2] = {0.0};
        double rwork[2] = {0.0};

        zgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeevx_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zgeevx_ reports workspace");
    }

    TEST_CASE("Condition estimates require both eigenvector sets");
    {
        const char balanc = 'N';
        const char jobvl = 'N';
        const char jobvr = 'V';
        const char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = 4;
        int info = -1;
        double _Complex a[1] = {2.0};
        double _Complex w[1] = {0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double scale[1] = {0.0};
        double abnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[4] = {0.0};
        double rwork[2] = {0.0, 0.0};

        zgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(-4, info, "zgeevx_ rejects condition-estimate requests without both eigenvector sets");
    }

    TEST_CASE("1x1 expert fallback");
    {
        const char balanc = 'N';
        const char jobvl = 'V';
        const char jobvr = 'V';
        const char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int ilo = 0;
        int ihi = 0;
        int lwork = 4;
        int info = -1;
        double _Complex a[1] = {3.0};
        double _Complex w[1] = {0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double scale[1] = {0.0};
        double abnrm = 0.0;
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[4] = {0.0};
        double rwork[2] = {0.0};

        zgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, ilo, "zgeevx_ sets ilo");
        ASSERT_EQ_INT(1, ihi, "zgeevx_ sets ihi");
        ASSERT_EQ_DBL(creal(w[0]), 3.0, 1.0E-12, "zgeevx_ returns eigenvalue real part");
        ASSERT_EQ_DBL(cimag(w[0]), 0.0, 1.0E-12, "zgeevx_ returns eigenvalue imaginary part");
        ASSERT_EQ_DBL(creal(vl[0]), 1.0, 1.0E-12, "zgeevx_ returns left identity eigenvector");
        ASSERT_EQ_DBL(creal(vr[0]), 1.0, 1.0E-12, "zgeevx_ returns right identity eigenvector");
        ASSERT_EQ_DBL(scale[0], 1.0, 1.0E-12, "zgeevx_ sets balancing scale");
        ASSERT_EQ_DBL(abnrm, 3.0, 1.0E-12, "zgeevx_ reports matrix norm");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "zgeevx_ sets reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "zgeevx_ sets eigenvector condition estimate");
    }

    TEST_CASE("2x2 diagonal matrix");
    {
        const char balanc = 'N';
        const char jobvl = 'V';
        const char jobvr = 'V';
        const char sense = 'B';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int ilo = 0;
        int ihi = 0;
        int lwork = 8;
        int info = -1;
        double _Complex a[4] = {2.0, 0.0, 0.0, 5.0};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex vl[4] = {0.0, 0.0, 0.0, 0.0};
        double _Complex vr[4] = {0.0, 0.0, 0.0, 0.0};
        double scale[2] = {0.0, 0.0};
        double abnrm = 0.0;
        double rconde[2] = {0.0, 0.0};
        double rcondv[2] = {0.0, 0.0};
        double _Complex work[8] = {0.0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};

        zgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeevx_ 2x2 diagonal case succeeds");
        ASSERT_EQ_INT(1, ilo, "zgeevx_ sets ilo for 2x2 case");
        ASSERT_EQ_INT(2, ihi, "zgeevx_ sets ihi for 2x2 case");
        ASSERT_TRUE(((fabs(creal(w[0]) - 2.0) <= 1.0E-12 && fabs(creal(w[1]) - 5.0) <= 1.0E-12) ||
                     (fabs(creal(w[0]) - 5.0) <= 1.0E-12 && fabs(creal(w[1]) - 2.0) <= 1.0E-12)),
                    "zgeevx_ returns diagonal eigenvalues");
        ASSERT_EQ_DBL(cimag(w[0]), 0.0, 1.0E-12, "zgeevx_ returns zero imaginary part for first eigenvalue");
        ASSERT_EQ_DBL(cimag(w[1]), 0.0, 1.0E-12, "zgeevx_ returns zero imaginary part for second eigenvalue");
        ASSERT_EQ_DBL(creal(vl[0]), 1.0, 1.0E-12, "zgeevx_ returns left identity basis entry (0,0)");
        ASSERT_EQ_DBL(cimag(vl[0]), 0.0, 1.0E-12, "zgeevx_ returns zero imaginary part in left basis entry (0,0)");
        ASSERT_EQ_DBL(creal(vl[1]), 0.0, 1.0E-12, "zgeevx_ returns left identity basis entry (1,0)");
        ASSERT_EQ_DBL(creal(vl[2]), 0.0, 1.0E-12, "zgeevx_ returns left identity basis entry (0,1)");
        ASSERT_EQ_DBL(creal(vl[3]), 1.0, 1.0E-12, "zgeevx_ returns left identity basis entry (1,1)");
        ASSERT_EQ_DBL(creal(vr[0]), 1.0, 1.0E-12, "zgeevx_ returns right identity basis entry (0,0)");
        ASSERT_EQ_DBL(cimag(vr[0]), 0.0, 1.0E-12, "zgeevx_ returns zero imaginary part in right basis entry (0,0)");
        ASSERT_EQ_DBL(creal(vr[1]), 0.0, 1.0E-12, "zgeevx_ returns right identity basis entry (1,0)");
        ASSERT_EQ_DBL(creal(vr[2]), 0.0, 1.0E-12, "zgeevx_ returns right identity basis entry (0,1)");
        ASSERT_EQ_DBL(creal(vr[3]), 1.0, 1.0E-12, "zgeevx_ returns right identity basis entry (1,1)");
        ASSERT_EQ_DBL(scale[0], 1.0, 1.0E-12, "zgeevx_ sets first balancing scale");
        ASSERT_EQ_DBL(scale[1], 1.0, 1.0E-12, "zgeevx_ sets second balancing scale");
        ASSERT_EQ_DBL(abnrm, 5.0, 1.0E-12, "zgeevx_ reports 2x2 matrix one-norm");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "zgeevx_ sets first reciprocal condition estimate");
        ASSERT_EQ_DBL(rconde[1], 1.0, 1.0E-12, "zgeevx_ sets second reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "zgeevx_ sets first eigenvector condition estimate");
        ASSERT_EQ_DBL(rcondv[1], 1.0, 1.0E-12, "zgeevx_ sets second eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_zgeevx_basic();
    print_test_summary("zgeevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
