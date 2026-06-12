/* Test for dggev3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggev3_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai, double *beta, double *vl, int *ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);

static void test_dggev3_basic(void) {
    TEST_SUITE("dggev3_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char jobvl = 'X';
        char jobvr = 'N';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double b[1] = {2.0};
        int ldb = 0;
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double vl[1] = {0.0};
        int ldvl = 0;
        double vr[1] = {0.0};
        int ldvr = 0;
        double work[1] = {0.0};
        int lwork = 0;
        int info = 0;

        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dggev3_ invalid jobvl info");

        jobvl = 'N';
        jobvr = 'X';
        info = 0;
        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dggev3_ invalid jobvr info");

        jobvr = 'N';
        n = -1;
        info = 0;
        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-3, info, "dggev3_ negative n info");

        n = 1;
        lda = 0;
        info = 0;
        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-5, info, "dggev3_ short lda info");

        lda = 1;
        ldb = 0;
        info = 0;
        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "dggev3_ short ldb info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double b[1] = {2.0};
        int ldb = 0;
        double alphar[1] = {7.0};
        double alphai[1] = {8.0};
        double beta[1] = {9.0};
        double vl[1] = {10.0};
        int ldvl = 0;
        double vr[1] = {11.0};
        int ldvr = 0;
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dggev3_ zero-size info");
        ASSERT_EQ_DBL(7.0, alphar[0], 0.0, "dggev3_ zero-size preserves alphar");
        ASSERT_EQ_DBL(8.0, alphai[0], 0.0, "dggev3_ zero-size preserves alphai");
        ASSERT_EQ_DBL(9.0, beta[0], 0.0, "dggev3_ zero-size preserves beta");
    }

    TEST_CASE("valid input extracts diagonal generalized eigenvalue components");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double b[4] = {5.0, 7.0, 6.0, 8.0};
        int ldb = 2;
        double alphar[2] = {-1.0, -1.0};
        double alphai[2] = {-1.0, -1.0};
        double beta[2] = {-1.0, -1.0};
        double vl[4] = {9.0, 9.0, 9.0, 9.0};
        int ldvl = 0;
        double vr[4] = {8.0, 8.0, 8.0, 8.0};
        int ldvr = 0;
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dggev3_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dggev3_ valid info");
        ASSERT_EQ_DBL(1.0, alphar[0], 0.0, "dggev3_ valid alphar[0]");
        ASSERT_EQ_DBL(4.0, alphar[1], 0.0, "dggev3_ valid alphar[1]");
        ASSERT_EQ_DBL(0.0, alphai[0], 0.0, "dggev3_ valid alphai[0]");
        ASSERT_EQ_DBL(0.0, alphai[1], 0.0, "dggev3_ valid alphai[1]");
        ASSERT_EQ_DBL(5.0, beta[0], 0.0, "dggev3_ valid beta[0]");
        ASSERT_EQ_DBL(8.0, beta[1], 0.0, "dggev3_ valid beta[1]");
        ASSERT_EQ_DBL(9.0, vl[0], 0.0, "dggev3_ valid preserves vl");
        ASSERT_EQ_DBL(8.0, vr[0], 0.0, "dggev3_ valid preserves vr");
    }
}

int main(void) {
    srand(42);
    test_dggev3_basic();
    print_test_summary("dggev3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
