#include "../test_common.h"
#include <blas_reference.h>

static void test_sgeev_basic(void) {
    TEST_SUITE("sgeev_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = -1;
        int info = -1;
        float a[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        float wr[2] = {0.0F, 0.0F};
        float wi[2] = {0.0F, 0.0F};
        float vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float vr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work[1] = {0.0F};

        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgeev_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 8.0F, "sgeev_ workspace query reports useful workspace");
    }

    TEST_CASE("Invalid lda uses sgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 2;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info = -1;
        float a[2] = {1.0F, 2.0F};
        float wr[2] = {0.0F, 0.0F};
        float wi[2] = {0.0F, 0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[8] = {0.0F};

        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, -5, "sgeev_ reports invalid lda using LAPACK numbering");
    }

    TEST_CASE("Insufficient workspace uses sgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 3;
        int lda = 3;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        int info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float wr[3] = {0.0F, 0.0F, 0.0F};
        float wi[3] = {0.0F, 0.0F, 0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[1] = {0.0F};

        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, -13, "sgeev_ reports insufficient workspace using LAPACK numbering");
    }

    TEST_CASE("1x1 requested eigenvectors return identity");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        int info = -1;
        float a[1] = {3.5F};
        float wr[1] = {0.0F};
        float wi[1] = {1.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[1] = {0.0F};

        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgeev_ 1x1 case succeeds");
        ASSERT_EQ_FLT(wr[0], 3.5F, 1.0E-6F, "sgeev_ returns the 1x1 eigenvalue");
        ASSERT_EQ_FLT(wi[0], 0.0F, 1.0E-6F, "sgeev_ 1x1 imaginary part is zero");
        ASSERT_EQ_FLT(vl[0], 1.0F, 1.0E-6F, "sgeev_ returns left eigenvector identity for 1x1");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0E-6F, "sgeev_ returns right eigenvector identity for 1x1");
    }

    TEST_CASE("2x2 rotation matrix returns conjugate pair");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 2;
        int lda = 2;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info = -1;
        float a[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        float wr[2] = {0.0F, 0.0F};
        float wi[2] = {0.0F, 0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[8] = {0.0F};
        float wi0_abs;

        sgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        wi0_abs = (wi[0] < 0.0F) ? -wi[0] : wi[0];
        ASSERT_EQ_INT(info, 0, "sgeev_ 2x2 rotation case succeeds");
        ASSERT_EQ_FLT(wr[0], 0.0F, 1.0E-5F, "sgeev_ first rotation eigenvalue has zero real part");
        ASSERT_EQ_FLT(wr[1], 0.0F, 1.0E-5F, "sgeev_ second rotation eigenvalue has zero real part");
        ASSERT_EQ_FLT(wi0_abs, 1.0F, 1.0E-5F, "sgeev_ rotation eigenvalue magnitude is one");
        ASSERT_EQ_FLT(wi[1], -wi[0], 1.0E-5F, "sgeev_ rotation eigenvalues form a conjugate pair");
    }
}

int main(void) {
    srand(42);
    test_sgeev_basic();
    print_test_summary("sgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
