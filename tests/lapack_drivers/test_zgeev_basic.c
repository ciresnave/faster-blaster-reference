
#include "../test_common.h"
#include <blas_reference.h>

static void test_zgeev_basic(void) {
    TEST_SUITE("zgeev_ basic");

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
        double _Complex a[4] = {0.0, 1.0, -1.0, 0.0};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex vl[4] = {0.0, 0.0, 0.0, 0.0};
        double _Complex vr[4] = {0.0, 0.0, 0.0, 0.0};
        double _Complex work[1] = {0.0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};

        zgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zgeev_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 4.0, "zgeev_ workspace query reports useful workspace");
    }

    TEST_CASE("Invalid lda uses zgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 2;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 4;
        int info = -1;
        double _Complex a[2] = {1.0, 2.0};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[4] = {0.0, 0.0, 0.0, 0.0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};

        zgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -5, "zgeev_ reports invalid lda using LAPACK numbering");
    }

    TEST_CASE("Insufficient workspace uses zgeev argument numbering");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 3;
        int lda = 3;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double _Complex w[3] = {0.0, 0.0, 0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        zgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, -12, "zgeev_ reports insufficient workspace using LAPACK numbering");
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
        double _Complex a[1] = {3.5};
        double _Complex w[1] = {0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[2] = {0.0, 0.0};

        zgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zgeev_ 1x1 case succeeds");
        ASSERT_EQ_DBL(creal(w[0]), 3.5, 1.0E-12, "zgeev_ returns the 1x1 eigenvalue real part");
        ASSERT_EQ_DBL(cimag(w[0]), 0.0, 1.0E-12, "zgeev_ returns the 1x1 eigenvalue imaginary part");
        ASSERT_EQ_DBL(creal(vl[0]), 1.0, 1.0E-12, "zgeev_ returns left eigenvector identity for 1x1");
        ASSERT_EQ_DBL(creal(vr[0]), 1.0, 1.0E-12, "zgeev_ returns right eigenvector identity for 1x1");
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
        double _Complex a[4] = {0.0, 1.0, -1.0, 0.0};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[4] = {0.0, 0.0, 0.0, 0.0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};
        double wi0_abs;

        zgeev_(&jobvl, &jobvr, &n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, &lwork, rwork, &info);

        wi0_abs = (cimag(w[0]) < 0.0) ? -cimag(w[0]) : cimag(w[0]);
        ASSERT_EQ_INT(info, 0, "zgeev_ 2x2 rotation case succeeds");
        ASSERT_EQ_DBL(creal(w[0]), 0.0, 1.0E-10, "zgeev_ first rotation eigenvalue has zero real part");
        ASSERT_EQ_DBL(creal(w[1]), 0.0, 1.0E-10, "zgeev_ second rotation eigenvalue has zero real part");
        ASSERT_EQ_DBL(wi0_abs, 1.0, 1.0E-10, "zgeev_ rotation eigenvalue magnitude is one");
        ASSERT_EQ_DBL(cimag(w[1]), -cimag(w[0]), 1.0E-10, "zgeev_ rotation eigenvalues form a conjugate pair");
    }
}

int main(void) {
    srand(42);
    test_zgeev_basic();
    print_test_summary("zgeev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
