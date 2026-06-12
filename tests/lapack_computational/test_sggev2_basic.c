/* Test for sggev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggev2_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);

static void test_sggev2_basic(void) {
    TEST_SUITE("sggev2_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char jobvl = 'X';
        char jobvr = 'N';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float b[1] = {2.0F};
        int ldb = 0;
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vl[1] = {0.0F};
        int ldvl = 0;
        float vr[1] = {0.0F};
        int ldvr = 0;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = 0;

        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "sggev2_ invalid jobvl info");

        jobvl = 'N';
        jobvr = 'X';
        info = 0;
        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "sggev2_ invalid jobvr info");

        jobvr = 'N';
        n = -1;
        info = 0;
        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-3, info, "sggev2_ negative n info");

        n = 1;
        lda = 0;
        info = 0;
        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-5, info, "sggev2_ short lda info");

        lda = 1;
        ldb = 0;
        info = 0;
        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "sggev2_ short ldb info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float b[1] = {2.0F};
        int ldb = 0;
        float alphar[1] = {7.0F};
        float alphai[1] = {8.0F};
        float beta[1] = {9.0F};
        float vl[1] = {10.0F};
        int ldvl = 0;
        float vr[1] = {11.0F};
        int ldvr = 0;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sggev2_ zero-size info");
        ASSERT_EQ_FLT(7.0F, alphar[0], 0.0F, "sggev2_ zero-size preserves alphar");
        ASSERT_EQ_FLT(8.0F, alphai[0], 0.0F, "sggev2_ zero-size preserves alphai");
        ASSERT_EQ_FLT(9.0F, beta[0], 0.0F, "sggev2_ zero-size preserves beta");
    }

    TEST_CASE("valid input extracts diagonal generalized eigenvalue components");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float b[4] = {5.0F, 7.0F, 6.0F, 8.0F};
        int ldb = 2;
        float alphar[2] = {-1.0F, -1.0F};
        float alphai[2] = {-1.0F, -1.0F};
        float beta[2] = {-1.0F, -1.0F};
        float vl[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        int ldvl = 0;
        float vr[4] = {8.0F, 8.0F, 8.0F, 8.0F};
        int ldvr = 0;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sggev2_(&jobvl, &jobvr, &n, a, &lda, b, &ldb, alphar, alphai, beta, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sggev2_ valid info");
        ASSERT_EQ_FLT(1.0F, alphar[0], 0.0F, "sggev2_ valid alphar[0]");
        ASSERT_EQ_FLT(4.0F, alphar[1], 0.0F, "sggev2_ valid alphar[1]");
        ASSERT_EQ_FLT(0.0F, alphai[0], 0.0F, "sggev2_ valid alphai[0]");
        ASSERT_EQ_FLT(0.0F, alphai[1], 0.0F, "sggev2_ valid alphai[1]");
        ASSERT_EQ_FLT(5.0F, beta[0], 0.0F, "sggev2_ valid beta[0]");
        ASSERT_EQ_FLT(8.0F, beta[1], 0.0F, "sggev2_ valid beta[1]");
        ASSERT_EQ_FLT(9.0F, vl[0], 0.0F, "sggev2_ valid preserves vl");
        ASSERT_EQ_FLT(8.0F, vr[0], 0.0F, "sggev2_ valid preserves vr");
    }
}

int main(void) {
    srand(42);
    test_sggev2_basic();
    print_test_summary("sggev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
