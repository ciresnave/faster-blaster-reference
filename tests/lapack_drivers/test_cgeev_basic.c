
#include "../test_common.h"
#include <blas_reference.h>

static void test_cgeev_basic(void) {
    TEST_SUITE("cgeev_ basic");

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
        float _Complex a[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        float _Complex w[2] = {0.0F, 0.0F};
        float _Complex vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float _Complex vr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cgeev_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 4.0F, "cgeev_ workspace query reports useful workspace");
    }

    TEST_CASE("Invalid lda uses cgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 2;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 4;
        int info = -1;
        float _Complex a[2] = {1.0F, 2.0F};
        float _Complex w[2] = {0.0F, 0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -5, "cgeev_ reports invalid lda using LAPACK numbering");
    }

    TEST_CASE("Insufficient workspace uses cgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 3;
        int lda = 3;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float _Complex w[3] = {0.0F, 0.0F, 0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

        cgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -12, "cgeev_ reports insufficient workspace using LAPACK numbering");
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
        float _Complex a[1] = {3.5F};
        float _Complex w[1] = {0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cgeev_ 1x1 case succeeds");
        ASSERT_EQ_FLT(crealf(w[0]), 3.5F, 1.0E-6F, "cgeev_ returns the 1x1 eigenvalue real part");
        ASSERT_EQ_FLT(cimagf(w[0]), 0.0F, 1.0E-6F, "cgeev_ returns the 1x1 eigenvalue imaginary part");
        ASSERT_EQ_FLT(crealf(vl[0]), 1.0F, 1.0E-6F, "cgeev_ returns left eigenvector identity for 1x1");
        ASSERT_EQ_FLT(crealf(vr[0]), 1.0F, 1.0E-6F, "cgeev_ returns right eigenvector identity for 1x1");
    }

    TEST_CASE("2x2 rotation matrix returns conjugate pair");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 2;
        int lda = 2;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 4;
        int info = -1;
        float _Complex a[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        float _Complex w[2] = {0.0F, 0.0F};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wi0_abs;

        cgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        wi0_abs = (cimagf(w[0]) < 0.0F) ? -cimagf(w[0]) : cimagf(w[0]);
        ASSERT_EQ_INT(info, 0, "cgeev_ 2x2 rotation case succeeds");
        ASSERT_EQ_FLT(crealf(w[0]), 0.0F, 1.0E-5F, "cgeev_ first rotation eigenvalue has zero real part");
        ASSERT_EQ_FLT(crealf(w[1]), 0.0F, 1.0E-5F, "cgeev_ second rotation eigenvalue has zero real part");
        ASSERT_EQ_FLT(wi0_abs, 1.0F, 1.0E-5F, "cgeev_ rotation eigenvalue magnitude is one");
        ASSERT_EQ_FLT(cimagf(w[1]), -cimagf(w[0]), 1.0E-5F, "cgeev_ rotation eigenvalues form a conjugate pair");
    }
}

int main(void) {
    srand(42);
    test_cgeev_basic();
    print_test_summary("cgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
