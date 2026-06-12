/* Test for dpptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpptrs_basic(void) {
    TEST_SUITE("dpptrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        double ap[1] = {NAN};
        double b[1] = {INFINITY};
        int ldb = 1;
        int info = -123;
        const double expected_ap[1] = {NAN};
        const double expected_b[1] = {INFINITY};
        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "dpptrs_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(ap, expected_ap, 1, 0.0), "dpptrs_ preserves AP");
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 1, 0.0), "dpptrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        double ap[1] = {2.0};
        double b[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "dpptrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        double ap[1] = {2.0};
        double b[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "dpptrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        double ap[1] = {2.0};
        double b[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "dpptrs negative nrhs info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        double ap[3] = {2.0, 1.0, 3.0};
        double b[2] = {8.0, 21.0};
        int ldb = 1;
        int info = 0;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "dpptrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        double ap[1] = {2.0};
        double b[1] = {8.0};
        int ldb = 1;
        int info = -1;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpptrs solve info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0E-12, "dpptrs solution");
    }

    TEST_CASE("nrhs=0 quick return preserves right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 0;
        double ap[3] = {2.0, 1.0, 2.0};
        double b[4] = {3.0, 4.0, 5.0, 6.0};
        int ldb = 2;
        int info = -1;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpptrs nrhs=0 info");
        ASSERT_EQ_DBL(b[0], 3.0, 0.0, "dpptrs nrhs=0 b0");
        ASSERT_EQ_DBL(b[1], 4.0, 0.0, "dpptrs nrhs=0 b1");
        ASSERT_EQ_DBL(b[2], 5.0, 0.0, "dpptrs nrhs=0 b2");
        ASSERT_EQ_DBL(b[3], 6.0, 0.0, "dpptrs nrhs=0 b3");
    }

    TEST_CASE("2x2 lower packed solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        double ap[3] = {2.0, 1.0, 2.0};
        double b[4] = {8.0, 12.0, 14.0, 11.0};
        int ldb = 2;
        int info = -1;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpptrs lower 2x2 info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dpptrs lower rhs0 x0");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dpptrs lower rhs0 x1");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0E-12, "dpptrs lower rhs1 x0");
        ASSERT_EQ_DBL(b[3], 1.0, 1.0E-12, "dpptrs lower rhs1 x1");
    }

    TEST_CASE("2x2 upper packed solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        double ap[3] = {2.0, 1.0, 2.0};
        double b[4] = {8.0, 12.0, 14.0, 11.0};
        int ldb = 2;
        int info = -1;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpptrs upper 2x2 info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dpptrs upper rhs0 x0");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dpptrs upper rhs0 x1");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0E-12, "dpptrs upper rhs1 x0");
        ASSERT_EQ_DBL(b[3], 1.0, 1.0E-12, "dpptrs upper rhs1 x1");
    }

    TEST_CASE("lower packed solve reports zero second diagonal before solving");
    {
        char uplo = 'L';
        int n = 3;
        int nrhs = 1;
        double ap[6] = {2.0, 1.0, -0.5, 0.0, 0.25, 3.0};
        double b[3] = {7.0, 8.0, 9.0};
        int ldb = 3;
        int info = -1;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "dpptrs lower singular info");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dpptrs lower singular preserves b0");
        ASSERT_EQ_DBL(b[1], 8.0, 0.0, "dpptrs lower singular preserves b1");
        ASSERT_EQ_DBL(b[2], 9.0, 0.0, "dpptrs lower singular preserves b2");
    }

    TEST_CASE("upper packed solve reports zero second diagonal before solving");
    {
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        double ap[6] = {2.0, 1.0, 0.0, -0.5, 0.25, 3.0};
        double b[3] = {7.0, 8.0, 9.0};
        int ldb = 3;
        int info = -1;

        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "dpptrs upper singular info");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dpptrs upper singular preserves b0");
        ASSERT_EQ_DBL(b[1], 8.0, 0.0, "dpptrs upper singular preserves b1");
        ASSERT_EQ_DBL(b[2], 9.0, 0.0, "dpptrs upper singular preserves b2");
    }
}

int main(void) {
    srand(42);
    test_dpptrs_basic();
    print_test_summary("dpptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
