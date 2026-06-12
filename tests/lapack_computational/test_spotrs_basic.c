/* Test for spotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spotrs_basic(void) {
    TEST_SUITE("spotrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        float A[1] = {NAN};
        int lda = 1;
        float B[1] = {INFINITY};
        int ldb = 1;
        int info = -123;
        const float expected_A[1] = {NAN};
        const float expected_B[1] = {INFINITY};
        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);
        ASSERT_TRUE(info == 0, "spotrs_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(A, expected_A, 1, 0.0F), "spotrs_ preserves A");
        ASSERT_TRUE(compare_float_array_ieee(B, expected_B, 1, 0.0F), "spotrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        float A[1] = {2.0F};
        int lda = 1;
        float B[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "spotrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        float A[1] = {2.0F};
        int lda = 1;
        float B[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "spotrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        float A[1] = {2.0F};
        int lda = 1;
        float B[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "spotrs negative nrhs info");
    }

    TEST_CASE("short leading dimensions report argument errors");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float A[4] = {2.0F, 1.0F, 0.0F, 3.0F};
        float B[2] = {8.0F, 21.0F};
        int info = 0;
        int lda_short = 1;
        int ldb_short = 1;
        int lda_ok = 2;

        spotrs_(&uplo, &n, &nrhs, A, &lda_short, B, &lda_ok, &info);
        ASSERT_EQ_INT(-5, info, "spotrs short lda info");

        info = 0;
        spotrs_(&uplo, &n, &nrhs, A, &lda_ok, B, &ldb_short, &info);
        ASSERT_EQ_INT(-7, info, "spotrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        float A[1] = {2.0F};
        int lda = 1;
        float B[1] = {8.0F};
        int ldb = 1;
        int info = -1;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spotrs solve info");
        ASSERT_EQ_FLT(B[0], 2.0F, 1.0E-6F, "spotrs solution");
    }

    TEST_CASE("nrhs=0 quick return preserves right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 0;
        float A[4] = {2.0F, 1.0F, 99.0F, 2.0F};
        int lda = 2;
        float B[4] = {3.0F, 4.0F, 5.0F, 6.0F};
        int ldb = 2;
        int info = -1;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spotrs nrhs=0 info");
        ASSERT_EQ_FLT(B[0], 3.0F, 0.0F, "spotrs nrhs=0 b0");
        ASSERT_EQ_FLT(B[1], 4.0F, 0.0F, "spotrs nrhs=0 b1");
        ASSERT_EQ_FLT(B[2], 5.0F, 0.0F, "spotrs nrhs=0 b2");
        ASSERT_EQ_FLT(B[3], 6.0F, 0.0F, "spotrs nrhs=0 b3");
    }

    TEST_CASE("2x2 lower-factor solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        float A[4] = {2.0F, 1.0F, 99.0F, 2.0F};
        int lda = 2;
        float B[4] = {8.0F, 12.0F, 14.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spotrs lower 2x2 info");
        ASSERT_EQ_FLT(B[0], 1.0F, 1.0E-6F, "spotrs lower rhs0 x0");
        ASSERT_EQ_FLT(B[1], 2.0F, 1.0E-6F, "spotrs lower rhs0 x1");
        ASSERT_EQ_FLT(B[2], 3.0F, 1.0E-6F, "spotrs lower rhs1 x0");
        ASSERT_EQ_FLT(B[3], 1.0F, 1.0E-6F, "spotrs lower rhs1 x1");
    }

    TEST_CASE("2x2 upper-factor solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        float A[4] = {2.0F, 77.0F, 1.0F, 2.0F};
        int lda = 2;
        float B[4] = {8.0F, 12.0F, 14.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spotrs upper 2x2 info");
        ASSERT_EQ_FLT(B[0], 1.0F, 1.0E-6F, "spotrs upper rhs0 x0");
        ASSERT_EQ_FLT(B[1], 2.0F, 1.0E-6F, "spotrs upper rhs0 x1");
        ASSERT_EQ_FLT(B[2], 3.0F, 1.0E-6F, "spotrs upper rhs1 x0");
        ASSERT_EQ_FLT(B[3], 1.0F, 1.0E-6F, "spotrs upper rhs1 x1");
    }
}

int main(void) {
    srand(42);
    test_spotrs_basic();
    print_test_summary("spotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
