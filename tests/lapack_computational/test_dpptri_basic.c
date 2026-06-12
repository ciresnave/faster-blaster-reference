/* Test for dpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpptri_basic(void) {
    TEST_SUITE("dpptri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double ap[1] = {NAN};
        int info = -123;
        const double expected_ap[1] = {NAN};

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "dpptri_ n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(ap, expected_ap, 1, 0.0), "dpptri_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double ap[1] = {2.0};
        int info = 0;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -1, "dpptri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double ap[1] = {2.0};
        int info = 0;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -2, "dpptri negative n info");
    }

    TEST_CASE("singular packed factor reports first zero diagonal");
    {
        char uplo = 'L';
        int n = 1;
        double ap[1] = {0.0};
        int info = 0;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 1, "dpptri singular factor info");
    }

    TEST_CASE("1x1 lower packed inverse returns expected value");
    {
        char uplo = 'L';
        int n = 1;
        double ap[1] = {2.0};
        int info = -1;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "dpptri inverse info");
        ASSERT_EQ_DBL(ap[0], 0.25, 1.0E-12, "dpptri inverse value");
    }

    TEST_CASE("2x2 lower packed inverse matches the dense inverse");
    {
        char uplo = 'L';
        int n = 2;
        double ap[3] = {2.0, 1.0, 2.0};
        int info = -1;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "dpptri lower 2x2 info");
        ASSERT_EQ_DBL(ap[0], 0.3125, 1.0E-12, "dpptri lower 2x2 a00");
        ASSERT_EQ_DBL(ap[1], -0.125, 1.0E-12, "dpptri lower 2x2 a10");
        ASSERT_EQ_DBL(ap[2], 0.25, 1.0E-12, "dpptri lower 2x2 a11");
    }

    TEST_CASE("2x2 upper packed inverse matches the dense inverse");
    {
        char uplo = 'U';
        int n = 2;
        double ap[3] = {2.0, 1.0, 2.0};
        int info = -1;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "dpptri upper 2x2 info");
        ASSERT_EQ_DBL(ap[0], 0.3125, 1.0E-12, "dpptri upper 2x2 a00");
        ASSERT_EQ_DBL(ap[1], -0.125, 1.0E-12, "dpptri upper 2x2 a01");
        ASSERT_EQ_DBL(ap[2], 0.25, 1.0E-12, "dpptri upper 2x2 a11");
    }

    TEST_CASE("reports the second diagonal when the packed factor is singular later");
    {
        char uplo = 'L';
        int n = 2;
        double ap[3] = {2.0, 1.0, 0.0};
        int info = -1;

        dpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 2, "dpptri second diagonal singular info");
        ASSERT_EQ_DBL(ap[0], 0.5, 1.0E-12, "dpptri second diagonal singular first inverse diag");
    }
}

int main(void) {
    srand(42);
    test_dpptri_basic();
    print_test_summary("dpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
