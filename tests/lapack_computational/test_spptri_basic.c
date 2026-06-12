/* Test for spptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spptri_basic(void) {
    TEST_SUITE("spptri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float ap[1] = {NAN};
        int info = -123;
        const float expected_ap[1] = {NAN};

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "spptri_ n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(ap, expected_ap, 1, 0.0F), "spptri_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float ap[1] = {2.0F};
        int info = 0;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -1, "spptri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float ap[1] = {2.0F};
        int info = 0;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -2, "spptri negative n info");
    }

    TEST_CASE("singular packed factor reports first zero diagonal");
    {
        char uplo = 'L';
        int n = 1;
        float ap[1] = {0.0F};
        int info = 0;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 1, "spptri singular factor info");
    }

    TEST_CASE("1x1 lower packed inverse returns expected value");
    {
        char uplo = 'L';
        int n = 1;
        float ap[1] = {2.0F};
        int info = -1;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "spptri inverse info");
        ASSERT_EQ_FLT(ap[0], 0.25F, 1.0E-6F, "spptri inverse value");
    }

    TEST_CASE("2x2 lower packed inverse matches the dense inverse");
    {
        char uplo = 'L';
        int n = 2;
        float ap[3] = {2.0F, 1.0F, 2.0F};
        int info = -1;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "spptri lower 2x2 info");
        ASSERT_EQ_FLT(ap[0], 0.3125F, 1.0E-6F, "spptri lower 2x2 a00");
        ASSERT_EQ_FLT(ap[1], -0.125F, 1.0E-6F, "spptri lower 2x2 a10");
        ASSERT_EQ_FLT(ap[2], 0.25F, 1.0E-6F, "spptri lower 2x2 a11");
    }

    TEST_CASE("2x2 upper packed inverse matches the dense inverse");
    {
        char uplo = 'U';
        int n = 2;
        float ap[3] = {2.0F, 1.0F, 2.0F};
        int info = -1;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "spptri upper 2x2 info");
        ASSERT_EQ_FLT(ap[0], 0.3125F, 1.0E-6F, "spptri upper 2x2 a00");
        ASSERT_EQ_FLT(ap[1], -0.125F, 1.0E-6F, "spptri upper 2x2 a01");
        ASSERT_EQ_FLT(ap[2], 0.25F, 1.0E-6F, "spptri upper 2x2 a11");
    }

    TEST_CASE("reports the second diagonal when the packed factor is singular later");
    {
        char uplo = 'L';
        int n = 2;
        float ap[3] = {2.0F, 1.0F, 0.0F};
        int info = -1;

        spptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 2, "spptri second diagonal singular info");
        ASSERT_EQ_FLT(ap[0], 0.5F, 1.0E-6F, "spptri second diagonal singular first inverse diag");
    }
}

int main(void) {
    srand(42);
    test_spptri_basic();
    print_test_summary("spptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
