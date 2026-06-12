/* Deterministic edge-case tests for cggbal_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cggbal_basic(void) {
    TEST_SUITE("cggbal_ basic");

    TEST_CASE("Rejects invalid job");
    {
        char job = 'X';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ilo = 0;
        int ihi = 0;
        int info = 0;
        float _Complex a[1] = {0.0F};
        float _Complex b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        cggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, -1, "cggbal_ rejects invalid job");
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
        float _Complex a[1] = {0.0F};
        float _Complex b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        cggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, -2, "cggbal_ rejects negative n");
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
        float _Complex a[1] = {0.0F};
        float _Complex b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        cggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);
        ASSERT_EQ_INT(info, -4, "cggbal_ rejects lda < n");

        lda = 1;
        info = 0;
        cggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);
        ASSERT_EQ_INT(info, -6, "cggbal_ rejects ldb < n");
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
        float _Complex a[1] = {0.0F};
        float _Complex b[1] = {0.0F};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        cggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, 0, "cggbal_ accepts n=0");
        ASSERT_EQ_INT(ilo, 1, "cggbal_ sets ilo to 1 on quick-return");
        ASSERT_EQ_INT(ihi, 0, "cggbal_ sets ihi to n on quick-return");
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
        float _Complex a[1] = {3.0F - (1.0F * _Complex_I)};
        float _Complex b[1] = {4.0F + (2.0F * _Complex_I)};
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float work[1] = {0.0F};

        cggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, 0, "cggbal_ accepts 1x1 input");
        ASSERT_EQ_INT(ilo, 1, "cggbal_ sets ilo to 1 for 1x1 input");
        ASSERT_EQ_INT(ihi, 1, "cggbal_ sets ihi to n for 1x1 input");
        ASSERT_EQ_FLT(lscale[0], 1.0F, 1.0e-6F, "cggbal_ initializes left scale to 1");
        ASSERT_EQ_FLT(rscale[0], 1.0F, 1.0e-6F, "cggbal_ initializes right scale to 1");
    }
}

int main(void) {
    test_cggbal_basic();
    print_test_summary("cggbal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
