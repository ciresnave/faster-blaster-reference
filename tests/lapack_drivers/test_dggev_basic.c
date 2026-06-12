#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dggev_basic(void) {
    TEST_SUITE("dggev_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = -1;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {1.0};
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[2] = {0.0};

        dggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dggev_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dggev_ reports workspace");
    }

    TEST_CASE("1x1 generalized eigen fallback");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info = -1;
        double a[1] = {6.0};
        double b[1] = {2.0};
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double work[8] = {0.0};

        dggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dggev_ 1x1 fallback succeeds");
        ASSERT_EQ_DBL(alphar[0], 3.0, 1.0E-12, "dggev_ returns generalized eigenvalue numerator after B inverse");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0E-12, "dggev_ returns zero imaginary part");
        ASSERT_EQ_DBL(beta[0], 1.0, 1.0E-12, "dggev_ returns unit beta for reduced problem");
        ASSERT_EQ_DBL(vl[0], 1.0, 1.0E-12, "dggev_ returns left identity eigenvector");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0E-12, "dggev_ returns right identity eigenvector");
    }
}

int main(void) {
    srand(42);
    test_dggev_basic();
    print_test_summary("dggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
