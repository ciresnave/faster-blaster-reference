/* Test for spotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spotrf_basic(void) {
    TEST_SUITE("spotrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float a[1] = {NAN};
        int lda = 1;
        int info = -123;
        const float expected_a[1] = {NAN};
        spotrf_(&uplo, &n, a, &lda, &info);
        ASSERT_TRUE(info == 0, "spotrf_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(a, expected_a, 1, 0.0F), "spotrf_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float a[1] = {4.0F};
        int lda = 1;
        int info = 0;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-1, info, "spotrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float a[1] = {4.0F};
        int lda = 1;
        int info = 0;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-2, info, "spotrf negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        float a[4] = {4.0F, 1.0F, 0.0F, 3.0F};
        int lda = 1;
        int info = 0;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-4, info, "spotrf short lda info");
    }

    TEST_CASE("non positive definite matrix reports pivot");
    {
        char uplo = 'L';
        int n = 1;
        float a[1] = {0.0F};
        int lda = 1;
        int info = 0;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(1, info, "spotrf non positive definite info");
    }

    TEST_CASE("1x1 lower factorization returns square root");
    {
        char uplo = 'L';
        int n = 1;
        float a[1] = {4.0F};
        int lda = 1;
        int info = -1;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotrf factorization info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotrf diagonal factor");
    }

    TEST_CASE("2x2 lower factorization produces the expected Cholesky factor");
    {
        char uplo = 'L';
        int n = 2;
        float a[4] = {4.0F, 2.0F, 99.0F, 5.0F};
        int lda = 2;
        int info = -1;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotrf lower 2x2 info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotrf lower 2x2 a00");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0E-6F, "spotrf lower 2x2 a10");
        ASSERT_EQ_FLT(a[3], 2.0F, 1.0E-6F, "spotrf lower 2x2 a11");
    }

    TEST_CASE("2x2 upper factorization produces the expected Cholesky factor");
    {
        char uplo = 'U';
        int n = 2;
        float a[4] = {4.0F, 77.0F, 2.0F, 5.0F};
        int lda = 2;
        int info = -1;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotrf upper 2x2 info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotrf upper 2x2 a00");
        ASSERT_EQ_FLT(a[2], 1.0F, 1.0E-6F, "spotrf upper 2x2 a01");
        ASSERT_EQ_FLT(a[3], 2.0F, 1.0E-6F, "spotrf upper 2x2 a11");
    }

    TEST_CASE("reports the second pivot when the Schur complement is nonpositive");
    {
        char uplo = 'L';
        int n = 2;
        float a[4] = {4.0F, 3.0F, 99.0F, 2.0F};
        int lda = 2;
        int info = -1;

        spotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(2, info, "spotrf second pivot failure info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotrf second pivot failure first diag");
        ASSERT_EQ_FLT(a[1], 1.5F, 1.0E-6F, "spotrf second pivot failure subdiag");
    }
}

int main(void) {
    srand(42);
    test_spotrf_basic();
    print_test_summary("spotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
