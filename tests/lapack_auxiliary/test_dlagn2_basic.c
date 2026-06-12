/* Focused tests for dlagn2_. */
#include "../test_common.h"

extern void dlagn2_(double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai, double *beta, int *info);

static void test_dlagn2_basic(void) {
    TEST_SUITE("dlagn2_ basic");

    TEST_CASE("returns the larger real eigenvalue when B is identity");
    {
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double b[4] = {1.0, 0.0, 0.0, 1.0};
        int ldb = 2;
        double alphar = 0.0;
        double alphai = 0.0;
        double beta = 0.0;
        int info = -1;

        dlagn2_(a, &lda, b, &ldb, &alphar, &alphai, &beta, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(alphar, 4.0, 1.0e-12, "alphar");
        ASSERT_EQ_DBL(alphai, 0.0, 0.0, "alphai");
        ASSERT_EQ_DBL(beta, 1.0, 0.0, "beta");
    }

    TEST_CASE("falls back to the singular-B stub path");
    {
        double a[4] = {3.0, 0.0, 0.0, 5.0};
        int lda = 2;
        double b[4] = {0.0, 0.0, 0.0, 0.0};
        int ldb = 2;
        double alphar = 7.0;
        double alphai = 8.0;
        double beta = 9.0;
        int info = -1;

        dlagn2_(a, &lda, b, &ldb, &alphar, &alphai, &beta, &info);
        ASSERT_EQ_INT(info, 0, "singular B info");
        ASSERT_EQ_DBL(alphar, 0.0, 0.0, "singular B alphar");
        ASSERT_EQ_DBL(alphai, 0.0, 0.0, "singular B alphai");
        ASSERT_EQ_DBL(beta, 1.0, 0.0, "singular B beta");
    }

    TEST_CASE("reports the null-pointer sentinel error");
    {
        int lda = 2;
        double b[4] = {0.0, 0.0, 0.0, 0.0};
        int ldb = 2;
        double alphar = 0.0;
        double alphai = 0.0;
        double beta = 0.0;
        int info = 0;

        dlagn2_(NULL, &lda, b, &ldb, &alphar, &alphai, &beta, &info);
        ASSERT_EQ_INT(info, -1, "null a info");
    }
}

int main(void) {
    test_dlagn2_basic();
    print_test_summary("dlagn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
