/* Test for sgeev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgeev2_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);

static void test_sgeev2_basic(void) {
    TEST_SUITE("sgeev2_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char jobvl = 'X';
        char jobvr = 'N';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vl[1] = {0.0F};
        int ldvl = 1;
        float vr[1] = {0.0F};
        int ldvr = 1;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = 0;

        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "sgeev2_ invalid jobvl info");

        jobvl = 'N';
        jobvr = 'X';
        info = 0;
        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "sgeev2_ invalid jobvr info");

        jobvr = 'N';
        n = -1;
        info = 0;
        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-3, info, "sgeev2_ negative n info");

        n = 1;
        lda = 0;
        info = 0;
        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-5, info, "sgeev2_ short lda info");

        lda = 1;
        jobvl = 'V';
        ldvl = 0;
        info = 0;
        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "sgeev2_ short ldvl info");

        jobvl = 'N';
        ldvl = 1;
        jobvr = 'V';
        ldvr = 0;
        info = 0;
        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-11, info, "sgeev2_ short ldvr info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float wr[1] = {7.0F};
        float wi[1] = {8.0F};
        float vl[1] = {9.0F};
        int ldvl = 1;
        float vr[1] = {10.0F};
        int ldvr = 1;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeev2_ zero-size info");
        ASSERT_EQ_FLT(7.0F, wr[0], 0.0F, "sgeev2_ zero-size preserves wr");
        ASSERT_EQ_FLT(8.0F, wi[0], 0.0F, "sgeev2_ zero-size preserves wi");
    }

    TEST_CASE("valid input extracts diagonal eigenvalues and initializes requested eigenvectors");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float wr[2] = {-1.0F, -1.0F};
        float wi[2] = {-1.0F, -1.0F};
        float vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldvl = 2;
        float vr[4] = {5.0F, 5.0F, 5.0F, 5.0F};
        int ldvr = 2;
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sgeev2_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeev2_ valid info");
        ASSERT_EQ_FLT(1.0F, wr[0], 0.0F, "sgeev2_ valid wr[0]");
        ASSERT_EQ_FLT(4.0F, wr[1], 0.0F, "sgeev2_ valid wr[1]");
        ASSERT_EQ_FLT(0.0F, wi[0], 0.0F, "sgeev2_ valid wi[0]");
        ASSERT_EQ_FLT(0.0F, wi[1], 0.0F, "sgeev2_ valid wi[1]");
        ASSERT_EQ_FLT(1.0F, vl[0], 0.0F, "sgeev2_ valid vl[0]");
        ASSERT_EQ_FLT(0.0F, vl[1], 0.0F, "sgeev2_ valid vl[1]");
        ASSERT_EQ_FLT(0.0F, vl[2], 0.0F, "sgeev2_ valid vl[2]");
        ASSERT_EQ_FLT(1.0F, vl[3], 0.0F, "sgeev2_ valid vl[3]");
        ASSERT_EQ_FLT(1.0F, vr[0], 0.0F, "sgeev2_ valid vr[0]");
        ASSERT_EQ_FLT(0.0F, vr[1], 0.0F, "sgeev2_ valid vr[1]");
        ASSERT_EQ_FLT(0.0F, vr[2], 0.0F, "sgeev2_ valid vr[2]");
        ASSERT_EQ_FLT(1.0F, vr[3], 0.0F, "sgeev2_ valid vr[3]");
    }
}

int main(void) {
    srand(42);
    test_sgeev2_basic();
    print_test_summary("sgeev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
