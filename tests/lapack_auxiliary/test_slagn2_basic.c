/* Test for slagn2_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slagn2_(float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *q, float *z, int *info);

static void test_slagn2_basic(void) {
    TEST_SUITE("slagn2_ basic");

    TEST_CASE("returns the larger real eigenvalue when B is identity");
    {
        float a[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float b[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 2;
        float alphar = 0.0F;
        float alphai = 0.0F;
        float beta = 0.0F;
        float q[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float z[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        int info = -1;

        slagn2_(a, &lda, b, &ldb, &alphar, &alphai, &beta, q, z, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(alphar, 4.0F, 1.0e-6F, "alphar");
        ASSERT_EQ_FLT(alphai, 0.0F, 0.0F, "alphai");
        ASSERT_EQ_FLT(beta, 1.0F, 0.0F, "beta");
        ASSERT_EQ_FLT(q[0], 1.0F, 0.0F, "q unchanged");
        ASSERT_EQ_FLT(z[0], 5.0F, 0.0F, "z unchanged");
    }

    TEST_CASE("falls back to the singular-B stub path");
    {
        float a[4] = {3.0F, 0.0F, 0.0F, 5.0F};
        int lda = 2;
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldb = 2;
        float alphar = 7.0F;
        float alphai = 8.0F;
        float beta = 9.0F;
        float q[1] = {0.0F};
        float z[1] = {0.0F};
        int info = -1;

        slagn2_(a, &lda, b, &ldb, &alphar, &alphai, &beta, q, z, &info);
        ASSERT_EQ_INT(info, 0, "singular B info");
        ASSERT_EQ_FLT(alphar, 0.0F, 0.0F, "singular B alphar");
        ASSERT_EQ_FLT(alphai, 0.0F, 0.0F, "singular B alphai");
        ASSERT_EQ_FLT(beta, 1.0F, 0.0F, "singular B beta");
    }

    TEST_CASE("reports the null-pointer sentinel error");
    {
        int lda = 2;
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldb = 2;
        float alphar = 0.0F;
        float alphai = 0.0F;
        float beta = 0.0F;
        float q[1] = {0.0F};
        float z[1] = {0.0F};
        int info = 0;

        slagn2_(NULL, &lda, b, &ldb, &alphar, &alphai, &beta, q, z, &info);
        ASSERT_EQ_INT(info, -1, "null a info");
    }
}

int main(void) {
    srand(42);
    test_slagn2_basic();
    print_test_summary("slagn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
