#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

static void test_cgeevx_basic(void) {
    TEST_SUITE("cgeevx_ basic");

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
        float _Complex a[1] = {2.0F};
        float _Complex w[1] = {0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float scale[1] = {0.0F};
        float abnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[2] = {0.0F};
        float rwork[2] = {0.0F};

        cgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeevx_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cgeevx_ reports workspace");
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
        float _Complex a[1] = {2.0F};
        float _Complex w[1] = {0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float scale[1] = {0.0F};
        float abnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[4] = {0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(-4, info, "cgeevx_ rejects condition-estimate requests without both eigenvector sets");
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
        float _Complex a[1] = {3.0F};
        float _Complex w[1] = {0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float scale[1] = {0.0F};
        float abnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[4] = {0.0F};
        float rwork[2] = {0.0F};

        cgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, ilo, "cgeevx_ sets ilo");
        ASSERT_EQ_INT(1, ihi, "cgeevx_ sets ihi");
        ASSERT_EQ_FLT(crealf(w[0]), 3.0F, 1.0E-6F, "cgeevx_ returns eigenvalue real part");
        ASSERT_EQ_FLT(cimagf(w[0]), 0.0F, 1.0E-6F, "cgeevx_ returns eigenvalue imaginary part");
        ASSERT_EQ_FLT(crealf(vl[0]), 1.0F, 1.0E-6F, "cgeevx_ returns left identity eigenvector");
        ASSERT_EQ_FLT(crealf(vr[0]), 1.0F, 1.0E-6F, "cgeevx_ returns right identity eigenvector");
        ASSERT_EQ_FLT(scale[0], 1.0F, 1.0E-6F, "cgeevx_ sets balancing scale");
        ASSERT_EQ_FLT(abnrm, 3.0F, 1.0E-6F, "cgeevx_ reports matrix norm");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "cgeevx_ sets reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "cgeevx_ sets eigenvector condition estimate");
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
        float _Complex a[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float _Complex w[2] = {0.0F, 0.0F};
        float _Complex vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float _Complex vr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float scale[2] = {0.0F, 0.0F};
        float abnrm = 0.0F;
        float rconde[2] = {0.0F, 0.0F};
        float rcondv[2] = {0.0F, 0.0F};
        float _Complex work[8] = {0.0F};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeevx_ 2x2 diagonal case succeeds");
        ASSERT_EQ_INT(1, ilo, "cgeevx_ sets ilo for 2x2 case");
        ASSERT_EQ_INT(2, ihi, "cgeevx_ sets ihi for 2x2 case");
        ASSERT_TRUE(((fabsf(crealf(w[0]) - 2.0F) <= 1.0E-6F && fabsf(crealf(w[1]) - 5.0F) <= 1.0E-6F) ||
                     (fabsf(crealf(w[0]) - 5.0F) <= 1.0E-6F && fabsf(crealf(w[1]) - 2.0F) <= 1.0E-6F)),
                    "cgeevx_ returns diagonal eigenvalues");
        ASSERT_EQ_FLT(cimagf(w[0]), 0.0F, 1.0E-6F, "cgeevx_ returns zero imaginary part for first eigenvalue");
        ASSERT_EQ_FLT(cimagf(w[1]), 0.0F, 1.0E-6F, "cgeevx_ returns zero imaginary part for second eigenvalue");
        ASSERT_EQ_FLT(crealf(vl[0]), 1.0F, 1.0E-6F, "cgeevx_ returns left identity basis entry (0,0)");
        ASSERT_EQ_FLT(cimagf(vl[0]), 0.0F, 1.0E-6F, "cgeevx_ returns zero imaginary part in left basis entry (0,0)");
        ASSERT_EQ_FLT(crealf(vl[1]), 0.0F, 1.0E-6F, "cgeevx_ returns left identity basis entry (1,0)");
        ASSERT_EQ_FLT(crealf(vl[2]), 0.0F, 1.0E-6F, "cgeevx_ returns left identity basis entry (0,1)");
        ASSERT_EQ_FLT(crealf(vl[3]), 1.0F, 1.0E-6F, "cgeevx_ returns left identity basis entry (1,1)");
        ASSERT_EQ_FLT(crealf(vr[0]), 1.0F, 1.0E-6F, "cgeevx_ returns right identity basis entry (0,0)");
        ASSERT_EQ_FLT(cimagf(vr[0]), 0.0F, 1.0E-6F, "cgeevx_ returns zero imaginary part in right basis entry (0,0)");
        ASSERT_EQ_FLT(crealf(vr[1]), 0.0F, 1.0E-6F, "cgeevx_ returns right identity basis entry (1,0)");
        ASSERT_EQ_FLT(crealf(vr[2]), 0.0F, 1.0E-6F, "cgeevx_ returns right identity basis entry (0,1)");
        ASSERT_EQ_FLT(crealf(vr[3]), 1.0F, 1.0E-6F, "cgeevx_ returns right identity basis entry (1,1)");
        ASSERT_EQ_FLT(scale[0], 1.0F, 1.0E-6F, "cgeevx_ sets first balancing scale");
        ASSERT_EQ_FLT(scale[1], 1.0F, 1.0E-6F, "cgeevx_ sets second balancing scale");
        ASSERT_EQ_FLT(abnrm, 5.0F, 1.0E-6F, "cgeevx_ reports 2x2 matrix one-norm");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "cgeevx_ sets first reciprocal condition estimate");
        ASSERT_EQ_FLT(rconde[1], 1.0F, 1.0E-6F, "cgeevx_ sets second reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "cgeevx_ sets first eigenvector condition estimate");
        ASSERT_EQ_FLT(rcondv[1], 1.0F, 1.0E-6F, "cgeevx_ sets second eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_cgeevx_basic();
    print_test_summary("cgeevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
