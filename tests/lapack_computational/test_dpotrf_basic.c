/* Test for dpotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpotrf_basic(void) {
    TEST_SUITE("dpotrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double a[1] = {NAN};
        int lda = 1;
        int info = -123;
        const double expected_a[1] = {NAN};
        dpotrf_(&uplo, &n, a, &lda, &info);
        ASSERT_TRUE(info == 0, "dpotrf_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(a, expected_a, 1, 0.0), "dpotrf_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double a[1] = {4.0};
        int lda = 1;
        int info = 0;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-1, info, "dpotrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double a[1] = {4.0};
        int lda = 1;
        int info = 0;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-2, info, "dpotrf negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        double a[4] = {4.0, 1.0, 0.0, 3.0};
        int lda = 1;
        int info = 0;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-4, info, "dpotrf short lda info");
    }

    TEST_CASE("non positive definite matrix reports pivot");
    {
        char uplo = 'L';
        int n = 1;
        double a[1] = {0.0};
        int lda = 1;
        int info = 0;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(1, info, "dpotrf non positive definite info");
    }

    TEST_CASE("1x1 lower factorization returns square root");
    {
        char uplo = 'L';
        int n = 1;
        double a[1] = {4.0};
        int lda = 1;
        int info = -1;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotrf factorization info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotrf diagonal factor");
    }

    TEST_CASE("2x2 lower factorization produces the expected Cholesky factor");
    {
        char uplo = 'L';
        int n = 2;
        double a[4] = {4.0, 2.0, 99.0, 5.0};
        int lda = 2;
        int info = -1;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotrf lower 2x2 info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotrf lower 2x2 a00");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0E-12, "dpotrf lower 2x2 a10");
        ASSERT_EQ_DBL(a[3], 2.0, 1.0E-12, "dpotrf lower 2x2 a11");
    }

    TEST_CASE("2x2 upper factorization produces the expected Cholesky factor");
    {
        char uplo = 'U';
        int n = 2;
        double a[4] = {4.0, 77.0, 2.0, 5.0};
        int lda = 2;
        int info = -1;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotrf upper 2x2 info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotrf upper 2x2 a00");
        ASSERT_EQ_DBL(a[2], 1.0, 1.0E-12, "dpotrf upper 2x2 a01");
        ASSERT_EQ_DBL(a[3], 2.0, 1.0E-12, "dpotrf upper 2x2 a11");
    }

    TEST_CASE("reports the second pivot when the Schur complement is nonpositive");
    {
        char uplo = 'L';
        int n = 2;
        double a[4] = {4.0, 3.0, 99.0, 2.0};
        int lda = 2;
        int info = -1;

        dpotrf_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(2, info, "dpotrf second pivot failure info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotrf second pivot failure first diag");
        ASSERT_EQ_DBL(a[1], 1.5, 1.0E-12, "dpotrf second pivot failure subdiag");
    }
}

int main(void) {
    srand(42);
    test_dpotrf_basic();
    print_test_summary("dpotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
