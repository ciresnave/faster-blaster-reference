#include "../test_common.h"
#include <blas_reference.h>

static void test_dgeev_basic(void) {
    TEST_SUITE("dgeev_ basic");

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
        double a[4] = {0.0, 1.0, -1.0, 0.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double vl[4] = {0.0, 0.0, 0.0, 0.0};
        double vr[4] = {0.0, 0.0, 0.0, 0.0};
        double work[1] = {0.0};

        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgeev_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 8.0, "dgeev_ workspace query reports useful workspace");
    }

    TEST_CASE("Invalid lda uses dgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 2;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info = -1;
        double a[2] = {1.0, 2.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[8] = {0.0};

        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, -5, "dgeev_ reports invalid lda using LAPACK numbering");
    }

    TEST_CASE("Insufficient workspace uses dgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 3;
        int lda = 3;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        int info = -1;
        double a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double wr[3] = {0.0, 0.0, 0.0};
        double wi[3] = {0.0, 0.0, 0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[1] = {0.0};

        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, -13, "dgeev_ reports insufficient workspace using LAPACK numbering");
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
        double a[1] = {3.5};
        double wr[1] = {0.0};
        double wi[1] = {1.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[1] = {0.0};

        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgeev_ 1x1 case succeeds");
        ASSERT_EQ_DBL(wr[0], 3.5, 1.0E-12, "dgeev_ returns the 1x1 eigenvalue");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0E-12, "dgeev_ 1x1 imaginary part is zero");
        ASSERT_EQ_DBL(vl[0], 1.0, 1.0E-12, "dgeev_ returns left eigenvector identity for 1x1");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0E-12, "dgeev_ returns right eigenvector identity for 1x1");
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
        double a[4] = {0.0, 1.0, -1.0, 0.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[8] = {0.0};
        double wi0_abs;

        dgeev_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        wi0_abs = (wi[0] < 0.0) ? -wi[0] : wi[0];
        ASSERT_EQ_INT(info, 0, "dgeev_ 2x2 rotation case succeeds");
        ASSERT_EQ_DBL(wr[0], 0.0, 1.0E-12, "dgeev_ first rotation eigenvalue has zero real part");
        ASSERT_EQ_DBL(wr[1], 0.0, 1.0E-12, "dgeev_ second rotation eigenvalue has zero real part");
        ASSERT_EQ_DBL(wi0_abs, 1.0, 1.0E-12, "dgeev_ rotation eigenvalue magnitude is one");
        ASSERT_EQ_DBL(wi[1], -wi[0], 1.0E-12, "dgeev_ rotation eigenvalues form a conjugate pair");
    }
}

int main(void) {
    srand(42);
    test_dgeev_basic();
    print_test_summary("dgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
