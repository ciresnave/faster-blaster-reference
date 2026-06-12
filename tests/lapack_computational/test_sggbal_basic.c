/* Deterministic edge-case tests for sggbal_. */
#include "../test_common.h"
#include <stdlib.h>

extern void sggbal_(const char *job, const int *n, float *a, const int *lda, float *b, const int *ldb, int *ilo, int *ihi, float *lscale, float *rscale, float *work, int *info);

static void test_sggbal_basic(void) {
    TEST_SUITE("sggbal_ basic");

    TEST_CASE("Rejects invalid job");
    {
        char job = 'X';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ilo = 0;
        int ihi = 0;
        int info = 0;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        sggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, -1, "sggbal_ rejects invalid job");
    }

    TEST_CASE("Rejects negative n");
    {
        char job = 'N';
        int n = -1;
        int lda = 1;
        int ldb = 1;
        int ilo = 0;
        int ihi = 0;
        int info = 0;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        sggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, -2, "sggbal_ rejects negative n");
    }

    TEST_CASE("Rejects invalid lda and ldb");
    {
        char job = 'N';
        int n = 1;
        int lda = 0;
        int ldb = 0;
        int ilo = 0;
        int ihi = 0;
        int info = 0;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        sggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);
        ASSERT_EQ_INT(info, -4, "sggbal_ rejects lda < n");

        lda = 1;
        info = 0;
        sggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);
        ASSERT_EQ_INT(info, -6, "sggbal_ rejects ldb < n");
    }

    TEST_CASE("n=0 quick-return initializes bounds");
    {
        char job = 'N';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        sggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, 0, "sggbal_ accepts n=0");
        ASSERT_EQ_INT(ilo, 1, "sggbal_ sets ilo to 1 on quick-return");
        ASSERT_EQ_INT(ihi, 0, "sggbal_ sets ihi to n on quick-return");
    }

    TEST_CASE("1x1 no-balancing case leaves unit scales");
    {
        char job = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float a[1] = {3.0F};
        float b[1] = {4.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        sggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, 0, "sggbal_ accepts 1x1 input");
        ASSERT_EQ_INT(ilo, 1, "sggbal_ sets ilo to 1 for 1x1 input");
        ASSERT_EQ_INT(ihi, 1, "sggbal_ sets ihi to n for 1x1 input");
        ASSERT_EQ_FLT(lscale[0], 1.0F, 1.0e-6F, "sggbal_ initializes left scale to 1");
        ASSERT_EQ_FLT(rscale[0], 1.0F, 1.0e-6F, "sggbal_ initializes right scale to 1");
    }
}

int main(void) {
    srand(42);
    test_sggbal_basic();
    print_test_summary("sggbal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
