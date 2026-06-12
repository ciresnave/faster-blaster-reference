/* Test for dpotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpotrs_basic(void) {
    TEST_SUITE("dpotrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        double A[1] = {NAN};
        int lda = 1;
        double B[1] = {INFINITY};
        int ldb = 1;
        int info = -123;
        const double expected_A[1] = {NAN};
        const double expected_B[1] = {INFINITY};
        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);
        ASSERT_TRUE(info == 0, "dpotrs_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(A, expected_A, 1, 0.0), "dpotrs_ preserves A");
        ASSERT_TRUE(compare_double_array_ieee(B, expected_B, 1, 0.0), "dpotrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        double A[1] = {2.0};
        int lda = 1;
        double B[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "dpotrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        double A[1] = {2.0};
        int lda = 1;
        double B[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "dpotrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        double A[1] = {2.0};
        int lda = 1;
        double B[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "dpotrs negative nrhs info");
    }

    TEST_CASE("short leading dimensions report argument errors");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        double A[4] = {2.0, 1.0, 0.0, 3.0};
        double B[2] = {8.0, 21.0};
        int info = 0;
        int lda_short = 1;
        int ldb_short = 1;
        int lda_ok = 2;

        dpotrs_(&uplo, &n, &nrhs, A, &lda_short, B, &lda_ok, &info);
        ASSERT_EQ_INT(-5, info, "dpotrs short lda info");

        info = 0;
        dpotrs_(&uplo, &n, &nrhs, A, &lda_ok, B, &ldb_short, &info);
        ASSERT_EQ_INT(-7, info, "dpotrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        double A[1] = {2.0};
        int lda = 1;
        double B[1] = {8.0};
        int ldb = 1;
        int info = -1;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpotrs solve info");
        ASSERT_EQ_DBL(B[0], 2.0, 1.0E-12, "dpotrs solution");
    }

    TEST_CASE("nrhs=0 quick return preserves right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 0;
        double A[4] = {2.0, 1.0, 99.0, 2.0};
        int lda = 2;
        double B[4] = {3.0, 4.0, 5.0, 6.0};
        int ldb = 2;
        int info = -1;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpotrs nrhs=0 info");
        ASSERT_EQ_DBL(B[0], 3.0, 0.0, "dpotrs nrhs=0 b0");
        ASSERT_EQ_DBL(B[1], 4.0, 0.0, "dpotrs nrhs=0 b1");
        ASSERT_EQ_DBL(B[2], 5.0, 0.0, "dpotrs nrhs=0 b2");
        ASSERT_EQ_DBL(B[3], 6.0, 0.0, "dpotrs nrhs=0 b3");
    }

    TEST_CASE("2x2 lower-factor solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        double A[4] = {2.0, 1.0, 99.0, 2.0};
        int lda = 2;
        double B[4] = {8.0, 12.0, 14.0, 11.0};
        int ldb = 2;
        int info = -1;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpotrs lower 2x2 info");
        ASSERT_EQ_DBL(B[0], 1.0, 1.0E-12, "dpotrs lower rhs0 x0");
        ASSERT_EQ_DBL(B[1], 2.0, 1.0E-12, "dpotrs lower rhs0 x1");
        ASSERT_EQ_DBL(B[2], 3.0, 1.0E-12, "dpotrs lower rhs1 x0");
        ASSERT_EQ_DBL(B[3], 1.0, 1.0E-12, "dpotrs lower rhs1 x1");
    }

    TEST_CASE("2x2 upper-factor solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        double A[4] = {2.0, 77.0, 1.0, 2.0};
        int lda = 2;
        double B[4] = {8.0, 12.0, 14.0, 11.0};
        int ldb = 2;
        int info = -1;

        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpotrs upper 2x2 info");
        ASSERT_EQ_DBL(B[0], 1.0, 1.0E-12, "dpotrs upper rhs0 x0");
        ASSERT_EQ_DBL(B[1], 2.0, 1.0E-12, "dpotrs upper rhs0 x1");
        ASSERT_EQ_DBL(B[2], 3.0, 1.0E-12, "dpotrs upper rhs1 x0");
        ASSERT_EQ_DBL(B[3], 1.0, 1.0E-12, "dpotrs upper rhs1 x1");
    }
}

int main(void) {
    srand(42);
    test_dpotrs_basic();
    print_test_summary("dpotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
