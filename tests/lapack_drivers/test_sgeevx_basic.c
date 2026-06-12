#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

static void test_sgeevx_basic(void) {
    TEST_SUITE("sgeevx_ basic");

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
        float a[1] = {2.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float scale[1] = {0.0F};
        float abnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "sgeevx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sgeevx_ reports workspace");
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
        float a[1] = {2.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float scale[1] = {0.0F};
        float abnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[4] = {0.0F};

        sgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(-4, info, "sgeevx_ rejects condition-estimate requests without both eigenvector sets");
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
        float a[1] = {5.0F};
        float wr[1] = {0.0F};
        float wi[1] = {1.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float scale[1] = {0.0F};
        float abnrm = 0.0F;
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "sgeevx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, ilo, "sgeevx_ sets ilo");
        ASSERT_EQ_INT(1, ihi, "sgeevx_ sets ihi");
        ASSERT_EQ_FLT(wr[0], 5.0F, 1.0E-6F, "sgeevx_ returns eigenvalue real part");
        ASSERT_EQ_FLT(wi[0], 0.0F, 1.0E-6F, "sgeevx_ returns eigenvalue imaginary part");
        ASSERT_EQ_FLT(vl[0], 1.0F, 1.0E-6F, "sgeevx_ returns left identity eigenvector");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0E-6F, "sgeevx_ returns right identity eigenvector");
        ASSERT_EQ_FLT(scale[0], 1.0F, 1.0E-6F, "sgeevx_ sets balancing scale");
        ASSERT_EQ_FLT(abnrm, 5.0F, 1.0E-6F, "sgeevx_ reports matrix norm");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "sgeevx_ sets reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "sgeevx_ sets eigenvector condition estimate");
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
        float a[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float wr[2] = {0.0F, 0.0F};
        float wi[2] = {0.0F, 0.0F};
        float vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float vr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float scale[2] = {0.0F, 0.0F};
        float abnrm = 0.0F;
        float rconde[2] = {0.0F, 0.0F};
        float rcondv[2] = {0.0F, 0.0F};
        float work[8] = {0.0F};

        sgeevx_(&balanc, &jobvl, &jobvr, &sense, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,
                rconde, rcondv, work, &lwork, iwork, &info);

        ASSERT_EQ_INT(0, info, "sgeevx_ 2x2 diagonal case succeeds");
        ASSERT_EQ_INT(1, ilo, "sgeevx_ sets ilo for 2x2 case");
        ASSERT_EQ_INT(2, ihi, "sgeevx_ sets ihi for 2x2 case");
        ASSERT_TRUE(((fabsf(wr[0] - 2.0F) <= 1.0E-6F && fabsf(wr[1] - 5.0F) <= 1.0E-6F) ||
                     (fabsf(wr[0] - 5.0F) <= 1.0E-6F && fabsf(wr[1] - 2.0F) <= 1.0E-6F)),
                    "sgeevx_ returns diagonal eigenvalues");
        ASSERT_EQ_FLT(wi[0], 0.0F, 1.0E-6F, "sgeevx_ returns zero imaginary part for first eigenvalue");
        ASSERT_EQ_FLT(wi[1], 0.0F, 1.0E-6F, "sgeevx_ returns zero imaginary part for second eigenvalue");
        ASSERT_EQ_FLT(vl[0], 1.0F, 1.0E-6F, "sgeevx_ returns left identity basis entry (0,0)");
        ASSERT_EQ_FLT(vl[1], 0.0F, 1.0E-6F, "sgeevx_ returns left identity basis entry (1,0)");
        ASSERT_EQ_FLT(vl[2], 0.0F, 1.0E-6F, "sgeevx_ returns left identity basis entry (0,1)");
        ASSERT_EQ_FLT(vl[3], 1.0F, 1.0E-6F, "sgeevx_ returns left identity basis entry (1,1)");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0E-6F, "sgeevx_ returns right identity basis entry (0,0)");
        ASSERT_EQ_FLT(vr[1], 0.0F, 1.0E-6F, "sgeevx_ returns right identity basis entry (1,0)");
        ASSERT_EQ_FLT(vr[2], 0.0F, 1.0E-6F, "sgeevx_ returns right identity basis entry (0,1)");
        ASSERT_EQ_FLT(vr[3], 1.0F, 1.0E-6F, "sgeevx_ returns right identity basis entry (1,1)");
        ASSERT_EQ_FLT(scale[0], 1.0F, 1.0E-6F, "sgeevx_ sets first balancing scale");
        ASSERT_EQ_FLT(scale[1], 1.0F, 1.0E-6F, "sgeevx_ sets second balancing scale");
        ASSERT_EQ_FLT(abnrm, 5.0F, 1.0E-6F, "sgeevx_ reports 2x2 matrix one-norm");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "sgeevx_ sets first reciprocal condition estimate");
        ASSERT_EQ_FLT(rconde[1], 1.0F, 1.0E-6F, "sgeevx_ sets second reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "sgeevx_ sets first eigenvector condition estimate");
        ASSERT_EQ_FLT(rcondv[1], 1.0F, 1.0E-6F, "sgeevx_ sets second eigenvector condition estimate");
    }
}

int main(void) {
    srand(42);
    test_sgeevx_basic();
    print_test_summary("sgeevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
