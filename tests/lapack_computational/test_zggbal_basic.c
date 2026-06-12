/* Deterministic edge-case tests for zggbal_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zggbal_basic(void) {
    TEST_SUITE("zggbal_ basic");

    TEST_CASE("Rejects invalid job");
    {
        char job = 'X';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ilo = 0;
        int ihi = 0;
        int info = 0;
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double work[1] = {0.0};

        zggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, -1, "zggbal_ rejects invalid job");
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
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double work[1] = {0.0};

        zggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, -2, "zggbal_ rejects negative n");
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
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double work[1] = {0.0};

        zggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);
        ASSERT_EQ_INT(info, -4, "zggbal_ rejects lda < n");

        lda = 1;
        info = 0;
        zggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);
        ASSERT_EQ_INT(info, -6, "zggbal_ rejects ldb < n");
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
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double work[1] = {0.0};

        zggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, 0, "zggbal_ accepts n=0");
        ASSERT_EQ_INT(ilo, 1, "zggbal_ sets ilo to 1 on quick-return");
        ASSERT_EQ_INT(ihi, 0, "zggbal_ sets ihi to n on quick-return");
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
        double _Complex a[1] = {3.0 - (1.0 * _Complex_I)};
        double _Complex b[1] = {4.0 + (2.0 * _Complex_I)};
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double work[1] = {0.0};

        zggbal_(&job, &n, a, &lda, b, &ldb, &ilo, &ihi, lscale, rscale, work, &info);

        ASSERT_EQ_INT(info, 0, "zggbal_ accepts 1x1 input");
        ASSERT_EQ_INT(ilo, 1, "zggbal_ sets ilo to 1 for 1x1 input");
        ASSERT_EQ_INT(ihi, 1, "zggbal_ sets ihi to n for 1x1 input");
        ASSERT_EQ_DBL(lscale[0], 1.0, 1.0e-12, "zggbal_ initializes left scale to 1");
        ASSERT_EQ_DBL(rscale[0], 1.0, 1.0e-12, "zggbal_ initializes right scale to 1");
    }
}

int main(void) {
    test_zggbal_basic();
    print_test_summary("zggbal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
