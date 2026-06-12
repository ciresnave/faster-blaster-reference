/* Test for ssytf2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void ssytf2_(const char *uplo, const int *n, float *A, const int *lda, int *ipiv, int *info);

static void test_ssytf2_basic(void) {
    TEST_SUITE("ssytf2_ basic");

    TEST_CASE("n=0 quick return preserves inputs");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int ipiv[2] = {7, 9};
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        ssytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "ssytf2 zero-size info");
        ASSERT_EQ_INT(7, ipiv[0], "ssytf2 zero-size ipiv0");
        ASSERT_EQ_INT(9, ipiv[1], "ssytf2 zero-size ipiv1");
        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "ssytf2 zero-size a0");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "ssytf2 zero-size a1");
        ASSERT_EQ_FLT(a[2], 3.0F, 0.0F, "ssytf2 zero-size a2");
        ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "ssytf2 zero-size a3");
    }

    TEST_CASE("upper path keeps diagonal matrix with one-by-one pivots");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {0, 0};
        int info = -1;
        float a[4] = {4.0F, 0.0F, 0.0F, 3.0F};

        ssytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "ssytf2 upper diagonal info");
        ASSERT_EQ_INT(1, ipiv[0], "ssytf2 upper diagonal ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "ssytf2 upper diagonal ipiv1");
        ASSERT_EQ_FLT(a[0], 4.0F, 0.0F, "ssytf2 upper diagonal a00");
        ASSERT_EQ_FLT(a[1], 0.0F, 0.0F, "ssytf2 upper diagonal a10");
        ASSERT_EQ_FLT(a[2], 0.0F, 0.0F, "ssytf2 upper diagonal a01");
        ASSERT_EQ_FLT(a[3], 3.0F, 0.0F, "ssytf2 upper diagonal a11");
    }

    TEST_CASE("upper path chooses a two-by-two pivot for dominant off-diagonal");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {0, 0};
        int info = -1;
        float a[4] = {0.0F, 2.0F, 2.0F, 0.0F};

        ssytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "ssytf2 upper 2x2 info");
        ASSERT_EQ_INT(-1, ipiv[0], "ssytf2 upper 2x2 ipiv0");
        ASSERT_EQ_INT(-1, ipiv[1], "ssytf2 upper 2x2 ipiv1");
        ASSERT_EQ_FLT(a[0], 0.0F, 0.0F, "ssytf2 upper 2x2 a00");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "ssytf2 upper 2x2 a10");
        ASSERT_EQ_FLT(a[2], 2.0F, 0.0F, "ssytf2 upper 2x2 a01");
        ASSERT_EQ_FLT(a[3], 0.0F, 0.0F, "ssytf2 upper 2x2 a11");
    }

    TEST_CASE("lower path scales the column and updates trailing diagonal");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {0, 0};
        int info = -1;
        float a[4] = {4.0F, 2.0F, 2.0F, 3.0F};

        ssytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "ssytf2 lower info");
        ASSERT_EQ_INT(1, ipiv[0], "ssytf2 lower ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "ssytf2 lower ipiv1");
        ASSERT_EQ_FLT(a[0], 4.0F, 0.0F, "ssytf2 lower a00");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0E-6F, "ssytf2 lower a10 scaled");
        ASSERT_EQ_FLT(a[2], 2.0F, 0.0F, "ssytf2 lower upper entry preserved");
        ASSERT_EQ_FLT(a[3], 2.9375F, 1.0E-6F, "ssytf2 lower a11 updated");
    }
}

int main(void) {
    srand(42);
    test_ssytf2_basic();
    print_test_summary("ssytf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
