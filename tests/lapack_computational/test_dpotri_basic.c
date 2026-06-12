/* Test for dpotri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpotri_basic(void) {
    TEST_SUITE("dpotri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double A[1] = {NAN};
        int lda = 1;
        int info = -123;
        const double expected_A[1] = {NAN};
        dpotri_(&uplo, &n, A, &lda, &info);
        ASSERT_TRUE(info == 0, "dpotri_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(A, expected_A, 1, 0.0), "dpotri_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double A[1] = {2.0};
        int lda = 1;
        int info = 0;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-1, info, "dpotri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double A[1] = {2.0};
        int lda = 1;
        int info = 0;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-2, info, "dpotri negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        double A[4] = {2.0, 0.0, 1.0, 3.0};
        int lda = 1;
        int info = 0;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(-4, info, "dpotri short lda info");
    }

    TEST_CASE("singular factor reports first zero diagonal");
    {
        char uplo = 'L';
        int n = 1;
        double A[1] = {0.0};
        int lda = 1;
        int info = 0;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(1, info, "dpotri singular factor info");
        ASSERT_EQ_DBL(A[0], 0.0, 0.0, "dpotri singular factor preserved entry");
    }

    TEST_CASE("1x1 lower-factor inverse returns expected result");
    {
        char uplo = 'L';
        int n = 1;
        double A[1] = {2.0};
        int lda = 1;
        int info = -1;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotri inverse info");
        ASSERT_EQ_DBL(A[0], 0.25, 1.0E-12, "dpotri inverse value");
    }

    TEST_CASE("2x2 lower-factor inverse fills the lower triangle with the dense inverse");
    {
        char uplo = 'L';
        int n = 2;
        double A[4] = {2.0, 1.0, 99.0, 2.0};
        int lda = 2;
        int info = -1;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotri lower 2x2 info");
        ASSERT_EQ_DBL(A[0], 0.3125, 1.0E-12, "dpotri lower 2x2 a00");
        ASSERT_EQ_DBL(A[1], -0.125, 1.0E-12, "dpotri lower 2x2 a10");
        ASSERT_EQ_DBL(A[3], 0.25, 1.0E-12, "dpotri lower 2x2 a11");
    }

    TEST_CASE("2x2 upper-factor inverse fills the upper triangle with the dense inverse");
    {
        char uplo = 'U';
        int n = 2;
        double A[4] = {2.0, 77.0, 1.0, 2.0};
        int lda = 2;
        int info = -1;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotri upper 2x2 info");
        ASSERT_EQ_DBL(A[0], 0.3125, 1.0E-12, "dpotri upper 2x2 a00");
        ASSERT_EQ_DBL(A[2], -0.125, 1.0E-12, "dpotri upper 2x2 a01");
        ASSERT_EQ_DBL(A[3], 0.25, 1.0E-12, "dpotri upper 2x2 a11");
    }

    TEST_CASE("reports a later zero diagonal from the triangular inverse step");
    {
        char uplo = 'L';
        int n = 2;
        double A[4] = {2.0, 1.0, 99.0, 0.0};
        int lda = 2;
        int info = -1;

        dpotri_(&uplo, &n, A, &lda, &info);

        ASSERT_EQ_INT(2, info, "dpotri second diagonal singular info");
    }
}

int main(void) {
    srand(42);
    test_dpotri_basic();
    print_test_summary("dpotri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
