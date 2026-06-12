/* Test for dpptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpptrf_basic(void) {
    TEST_SUITE("dpptrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double ap[1] = {NAN};
        int info = -123;
        const double expected_ap[1] = {NAN};
        dpptrf_(&uplo, &n, ap, &info);
        ASSERT_TRUE(info == 0, "dpptrf_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(ap, expected_ap, 1, 0.0), "dpptrf_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double ap[1] = {4.0};
        int info = 0;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-1, info, "dpptrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double ap[1] = {4.0};
        int info = 0;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-2, info, "dpptrf negative n info");
    }

    TEST_CASE("non positive definite packed matrix reports pivot");
    {
        char uplo = 'L';
        int n = 1;
        double ap[1] = {0.0};
        int info = 0;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(1, info, "dpptrf non positive definite info");
    }

    TEST_CASE("1x1 lower packed factorization returns square root");
    {
        char uplo = 'L';
        int n = 1;
        double ap[1] = {4.0};
        int info = -1;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "dpptrf factorization info");
        ASSERT_EQ_DBL(ap[0], 2.0, 1.0E-12, "dpptrf packed diagonal factor");
    }

    TEST_CASE("2x2 lower packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'L';
        int n = 2;
        double ap[3] = {4.0, 2.0, 5.0};
        int info = -1;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "dpptrf lower 2x2 info");
        ASSERT_EQ_DBL(ap[0], 2.0, 1.0E-12, "dpptrf lower 2x2 d0");
        ASSERT_EQ_DBL(ap[1], 1.0, 1.0E-12, "dpptrf lower 2x2 subdiag");
        ASSERT_EQ_DBL(ap[2], 2.0, 1.0E-12, "dpptrf lower 2x2 d1");
    }

    TEST_CASE("2x2 upper packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'U';
        int n = 2;
        double ap[3] = {4.0, 2.0, 5.0};
        int info = -1;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "dpptrf upper 2x2 info");
        ASSERT_EQ_DBL(ap[0], 2.0, 1.0E-12, "dpptrf upper 2x2 d0");
        ASSERT_EQ_DBL(ap[1], 1.0, 1.0E-12, "dpptrf upper 2x2 superdiag");
        ASSERT_EQ_DBL(ap[2], 2.0, 1.0E-12, "dpptrf upper 2x2 d1");
    }

    TEST_CASE("reports failure at the second pivot when the Schur complement is nonpositive");
    {
        char uplo = 'L';
        int n = 2;
        double ap[3] = {4.0, 3.0, 2.0};
        int info = -1;

        dpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(2, info, "dpptrf second pivot failure info");
        ASSERT_EQ_DBL(ap[0], 2.0, 1.0E-12, "dpptrf second pivot failure first diag");
        ASSERT_EQ_DBL(ap[1], 1.5, 1.0E-12, "dpptrf second pivot failure multiplier");
    }
}

int main(void) {
    srand(42);
    test_dpptrf_basic();
    print_test_summary("dpptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
