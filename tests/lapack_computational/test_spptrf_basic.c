/* Test for spptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spptrf_basic(void) {
    TEST_SUITE("spptrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float ap[1] = {NAN};
        int info = -123;
        const float expected_ap[1] = {NAN};
        spptrf_(&uplo, &n, ap, &info);
        ASSERT_TRUE(info == 0, "spptrf_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(ap, expected_ap, 1, 0.0F), "spptrf_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float ap[1] = {4.0F};
        int info = 0;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-1, info, "spptrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float ap[1] = {4.0F};
        int info = 0;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-2, info, "spptrf negative n info");
    }

    TEST_CASE("non positive definite packed matrix reports pivot");
    {
        char uplo = 'L';
        int n = 1;
        float ap[1] = {0.0F};
        int info = 0;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(1, info, "spptrf non positive definite info");
    }

    TEST_CASE("1x1 lower packed factorization returns square root");
    {
        char uplo = 'L';
        int n = 1;
        float ap[1] = {4.0F};
        int info = -1;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "spptrf factorization info");
        ASSERT_EQ_FLT(ap[0], 2.0F, 1.0E-6F, "spptrf packed diagonal factor");
    }

    TEST_CASE("2x2 lower packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'L';
        int n = 2;
        float ap[3] = {4.0F, 2.0F, 5.0F};
        int info = -1;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "spptrf lower 2x2 info");
        ASSERT_EQ_FLT(ap[0], 2.0F, 1.0E-6F, "spptrf lower 2x2 d0");
        ASSERT_EQ_FLT(ap[1], 1.0F, 1.0E-6F, "spptrf lower 2x2 subdiag");
        ASSERT_EQ_FLT(ap[2], 2.0F, 1.0E-6F, "spptrf lower 2x2 d1");
    }

    TEST_CASE("2x2 upper packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'U';
        int n = 2;
        float ap[3] = {4.0F, 2.0F, 5.0F};
        int info = -1;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "spptrf upper 2x2 info");
        ASSERT_EQ_FLT(ap[0], 2.0F, 1.0E-6F, "spptrf upper 2x2 d0");
        ASSERT_EQ_FLT(ap[1], 1.0F, 1.0E-6F, "spptrf upper 2x2 superdiag");
        ASSERT_EQ_FLT(ap[2], 2.0F, 1.0E-6F, "spptrf upper 2x2 d1");
    }

    TEST_CASE("reports failure at the second pivot when the Schur complement is nonpositive");
    {
        char uplo = 'L';
        int n = 2;
        float ap[3] = {4.0F, 3.0F, 2.0F};
        int info = -1;

        spptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(2, info, "spptrf second pivot failure info");
        ASSERT_EQ_FLT(ap[0], 2.0F, 1.0E-6F, "spptrf second pivot failure first diag");
        ASSERT_EQ_FLT(ap[1], 1.5F, 1.0E-6F, "spptrf second pivot failure multiplier");
    }
}

int main(void) {
    srand(42);
    test_spptrf_basic();
    print_test_summary("spptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
