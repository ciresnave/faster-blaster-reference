/* Test for spptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spptrs_basic(void) {
    TEST_SUITE("spptrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        float ap[1] = {NAN};
        float b[1] = {INFINITY};
        int ldb = 1;
        int info = -123;
        const float expected_ap[1] = {NAN};
        const float expected_b[1] = {INFINITY};
        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "spptrs_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(ap, expected_ap, 1, 0.0F), "spptrs_ preserves AP");
        ASSERT_TRUE(compare_float_array_ieee(b, expected_b, 1, 0.0F), "spptrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        float ap[1] = {2.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "spptrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        float ap[1] = {2.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "spptrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        float ap[1] = {2.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "spptrs negative nrhs info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float b[2] = {8.0F, 21.0F};
        int ldb = 1;
        int info = 0;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "spptrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        float ap[1] = {2.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        int info = -1;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spptrs solve info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0E-6F, "spptrs solution");
    }

    TEST_CASE("nrhs=0 quick return preserves right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 0;
        float ap[3] = {2.0F, 1.0F, 2.0F};
        float b[4] = {3.0F, 4.0F, 5.0F, 6.0F};
        int ldb = 2;
        int info = -1;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spptrs nrhs=0 info");
        ASSERT_EQ_FLT(b[0], 3.0F, 0.0F, "spptrs nrhs=0 b0");
        ASSERT_EQ_FLT(b[1], 4.0F, 0.0F, "spptrs nrhs=0 b1");
        ASSERT_EQ_FLT(b[2], 5.0F, 0.0F, "spptrs nrhs=0 b2");
        ASSERT_EQ_FLT(b[3], 6.0F, 0.0F, "spptrs nrhs=0 b3");
    }

    TEST_CASE("2x2 lower packed solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        float ap[3] = {2.0F, 1.0F, 2.0F};
        float b[4] = {8.0F, 12.0F, 14.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spptrs lower 2x2 info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-6F, "spptrs lower rhs0 x0");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-6F, "spptrs lower rhs0 x1");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0E-6F, "spptrs lower rhs1 x0");
        ASSERT_EQ_FLT(b[3], 1.0F, 1.0E-6F, "spptrs lower rhs1 x1");
    }

    TEST_CASE("2x2 upper packed solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        float ap[3] = {2.0F, 1.0F, 2.0F};
        float b[4] = {8.0F, 12.0F, 14.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spptrs upper 2x2 info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-6F, "spptrs upper rhs0 x0");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-6F, "spptrs upper rhs0 x1");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0E-6F, "spptrs upper rhs1 x0");
        ASSERT_EQ_FLT(b[3], 1.0F, 1.0E-6F, "spptrs upper rhs1 x1");
    }

    TEST_CASE("lower packed solve reports zero second diagonal before solving");
    {
        char uplo = 'L';
        int n = 3;
        int nrhs = 1;
        float ap[6] = {2.0F, 1.0F, -0.5F, 0.0F, 0.25F, 3.0F};
        float b[3] = {7.0F, 8.0F, 9.0F};
        int ldb = 3;
        int info = -1;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "spptrs lower singular info");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "spptrs lower singular preserves b0");
        ASSERT_EQ_FLT(b[1], 8.0F, 0.0F, "spptrs lower singular preserves b1");
        ASSERT_EQ_FLT(b[2], 9.0F, 0.0F, "spptrs lower singular preserves b2");
    }

    TEST_CASE("upper packed solve reports zero second diagonal before solving");
    {
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        float ap[6] = {2.0F, 1.0F, 0.0F, -0.5F, 0.25F, 3.0F};
        float b[3] = {7.0F, 8.0F, 9.0F};
        int ldb = 3;
        int info = -1;

        spptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "spptrs upper singular info");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "spptrs upper singular preserves b0");
        ASSERT_EQ_FLT(b[1], 8.0F, 0.0F, "spptrs upper singular preserves b1");
        ASSERT_EQ_FLT(b[2], 9.0F, 0.0F, "spptrs upper singular preserves b2");
    }
}

int main(void) {
    srand(42);
    test_spptrs_basic();
    print_test_summary("spptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
