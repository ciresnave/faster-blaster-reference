/* Test for spotri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spotri_basic(void) {
    TEST_SUITE("spotri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float A[1] = {NAN};
        int lda = 1;
        int info = -123;
        const float expected_A[1] = {NAN};
        spotri_(&uplo, &n, A, &lda, &info);
        ASSERT_TRUE(info == 0, "spotri_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(A, expected_A, 1, 0.0F), "spotri_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float A[1] = {2.0F};
        int lda = 1;
        int info = 0;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-1, info, "spotri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float A[1] = {2.0F};
        int lda = 1;
        int info = 0;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-2, info, "spotri negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        float A[4] = {2.0F, 0.0F, 1.0F, 3.0F};
        int lda = 1;
        int info = 0;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-4, info, "spotri short lda info");
    }

    TEST_CASE("singular factor reports first zero diagonal");
    {
        char uplo = 'L';
        int n = 1;
        float A[1] = {0.0F};
        int lda = 1;
        int info = 0;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(1, info, "spotri singular factor info");
        ASSERT_EQ_FLT(A[0], 0.0F, 0.0F, "spotri singular factor preserved entry");
    }

    TEST_CASE("1x1 lower-factor inverse returns expected result");
    {
        char uplo = 'L';
        int n = 1;
        float A[1] = {2.0F};
        int lda = 1;
        int info = -1;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotri inverse info");
        ASSERT_EQ_FLT(A[0], 0.25F, 1.0E-6F, "spotri inverse value");
    }

    TEST_CASE("2x2 lower-factor inverse fills the lower triangle with the dense inverse");
    {
        char uplo = 'L';
        int n = 2;
        float A[4] = {2.0F, 1.0F, 99.0F, 2.0F};
        int lda = 2;
        int info = -1;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotri lower 2x2 info");
        ASSERT_EQ_FLT(A[0], 0.3125F, 1.0E-6F, "spotri lower 2x2 a00");
        ASSERT_EQ_FLT(A[1], -0.125F, 1.0E-6F, "spotri lower 2x2 a10");
        ASSERT_EQ_FLT(A[3], 0.25F, 1.0E-6F, "spotri lower 2x2 a11");
    }

    TEST_CASE("2x2 upper-factor inverse fills the upper triangle with the dense inverse");
    {
        char uplo = 'U';
        int n = 2;
        float A[4] = {2.0F, 77.0F, 1.0F, 2.0F};
        int lda = 2;
        int info = -1;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotri upper 2x2 info");
        ASSERT_EQ_FLT(A[0], 0.3125F, 1.0E-6F, "spotri upper 2x2 a00");
        ASSERT_EQ_FLT(A[2], -0.125F, 1.0E-6F, "spotri upper 2x2 a01");
        ASSERT_EQ_FLT(A[3], 0.25F, 1.0E-6F, "spotri upper 2x2 a11");
    }

    TEST_CASE("reports a later zero diagonal from the triangular inverse step");
    {
        char uplo = 'L';
        int n = 2;
        float A[4] = {2.0F, 1.0F, 99.0F, 0.0F};
        int lda = 2;
        int info = -1;

        spotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(2, info, "spotri second diagonal singular info");
    }
}

int main(void) {
    srand(42);
    test_spotri_basic();
    print_test_summary("spotri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
