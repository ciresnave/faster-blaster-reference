#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_sggev_basic(void) {
    TEST_SUITE("sggev_ basic");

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
        float a[1] = {2.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[1] = {0.0F};

        sggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggev_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 8.0F, "sggev_ reports workspace");
    }

    TEST_CASE("Invalid left eigenvector job is rejected");
    {
        char jobvl = 'X';
        char jobvr = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[8] = {0.0F};

        sggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "sggev_ rejects invalid jobvl");
    }

    TEST_CASE("Singular B reports factorization failure");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info = -1;
        float a[1] = {6.0F};
        float b[1] = {0.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[8] = {0.0F};

        sggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "sggev_ reports singular B through LU factorization");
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
        float a[1] = {6.0F};
        float b[1] = {2.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float work[8] = {0.0F};

        sggev_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggev_ 1x1 fallback succeeds");
        ASSERT_EQ_FLT(alphar[0], 3.0F, 1.0E-6F, "sggev_ returns reduced alpha real part");
        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0E-6F, "sggev_ returns zero imaginary part");
        ASSERT_EQ_FLT(beta[0], 1.0F, 1.0E-6F, "sggev_ returns unit beta for reduced problem");
        ASSERT_EQ_FLT(vl[0], 1.0F, 1.0E-6F, "sggev_ returns left identity eigenvector");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0E-6F, "sggev_ returns right identity eigenvector");
    }
}

int main(void) {
    srand(42);
    test_sggev_basic();
    print_test_summary("sggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
