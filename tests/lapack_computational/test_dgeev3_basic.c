/* Test for dgeev3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeev3_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);

static void test_dgeev3_basic(void) {
    TEST_SUITE("dgeev3_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char jobvl = 'X';
        char jobvr = 'N';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vl[1] = {0.0};
        int ldvl = 1;
        double vr[1] = {0.0};
        int ldvr = 1;
        double work[1] = {0.0};
        int lwork = 0;
        int info = 0;

        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dgeev3_ invalid jobvl info");

        jobvl = 'N';
        jobvr = 'X';
        info = 0;
        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dgeev3_ invalid jobvr info");

        jobvr = 'N';
        n = -1;
        info = 0;
        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-3, info, "dgeev3_ negative n info");

        n = 1;
        lda = 0;
        info = 0;
        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-5, info, "dgeev3_ short lda info");

        lda = 1;
        jobvl = 'V';
        ldvl = 0;
        info = 0;
        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "dgeev3_ short ldvl info");

        jobvl = 'N';
        ldvl = 1;
        jobvr = 'V';
        ldvr = 0;
        info = 0;
        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        ASSERT_EQ_INT(-11, info, "dgeev3_ short ldvr info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double wr[1] = {7.0};
        double wi[1] = {8.0};
        double vl[1] = {9.0};
        int ldvl = 1;
        double vr[1] = {10.0};
        int ldvr = 1;
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeev3_ zero-size info");
        ASSERT_EQ_DBL(7.0, wr[0], 0.0, "dgeev3_ zero-size preserves wr");
        ASSERT_EQ_DBL(8.0, wi[0], 0.0, "dgeev3_ zero-size preserves wi");
    }

    TEST_CASE("valid input extracts diagonal eigenvalues and initializes requested eigenvectors");
    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double wr[2] = {-1.0, -1.0};
        double wi[2] = {-1.0, -1.0};
        double vl[4] = {0.0, 0.0, 0.0, 0.0};
        int ldvl = 2;
        double vr[4] = {5.0, 5.0, 5.0, 5.0};
        int ldvr = 2;
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dgeev3_(&jobvl, &jobvr, &n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeev3_ valid info");
        ASSERT_EQ_DBL(1.0, wr[0], 0.0, "dgeev3_ valid wr[0]");
        ASSERT_EQ_DBL(4.0, wr[1], 0.0, "dgeev3_ valid wr[1]");
        ASSERT_EQ_DBL(0.0, wi[0], 0.0, "dgeev3_ valid wi[0]");
        ASSERT_EQ_DBL(0.0, wi[1], 0.0, "dgeev3_ valid wi[1]");
        ASSERT_EQ_DBL(1.0, vl[0], 0.0, "dgeev3_ valid vl[0]");
        ASSERT_EQ_DBL(0.0, vl[1], 0.0, "dgeev3_ valid vl[1]");
        ASSERT_EQ_DBL(0.0, vl[2], 0.0, "dgeev3_ valid vl[2]");
        ASSERT_EQ_DBL(1.0, vl[3], 0.0, "dgeev3_ valid vl[3]");
        ASSERT_EQ_DBL(1.0, vr[0], 0.0, "dgeev3_ valid vr[0]");
        ASSERT_EQ_DBL(0.0, vr[1], 0.0, "dgeev3_ valid vr[1]");
        ASSERT_EQ_DBL(0.0, vr[2], 0.0, "dgeev3_ valid vr[2]");
        ASSERT_EQ_DBL(1.0, vr[3], 0.0, "dgeev3_ valid vr[3]");
    }
}

int main(void) {
    srand(42);
    test_dgeev3_basic();
    print_test_summary("dgeev3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
