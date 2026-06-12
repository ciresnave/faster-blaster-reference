/* Test for dpbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpbtrs_basic(void) {
    TEST_SUITE("dpbtrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int nrhs = 1;
        double ab[1] = {NAN};
        int ldab = 1;
        double b[1] = {INFINITY};
        int ldb = 1;
        int info = -123;
        const double expected_ab[1] = {NAN};
        const double expected_b[1] = {INFINITY};
        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "dpbtrs_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(ab, expected_ab, 1, 0.0), "dpbtrs_ preserves AB");
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 1, 0.0), "dpbtrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        double ab[1] = {2.0};
        int ldab = 1;
        double b[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "dpbtrs invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        int nrhs = 1;
        double ab[1] = {2.0};
        int ldab = 1;
        double b[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "dpbtrs negative kd info");
    }

    TEST_CASE("negative n and nrhs report argument errors");
    {
        char uplo = 'L';
        int n = -1;
        int kd = 0;
        int nrhs = 1;
        double ab[1] = {2.0};
        int ldab = 1;
        double b[1] = {8.0};
        int ldb = 1;
        int info = 0;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "dpbtrs negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_EQ_INT(-4, info, "dpbtrs negative nrhs info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        double ab[2] = {2.0, 0.5};
        int ldab = 1;
        double b[2] = {8.0, 3.0};
        int ldb = 2;
        int info = 0;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "dpbtrs short ldab info");
    }

    TEST_CASE("short right-hand-side leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        double ab[4] = {2.0, 0.5, 3.0, 0.0};
        int ldab = 2;
        double b[2] = {8.0, 3.0};
        int ldb = 1;
        int info = 0;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-8, info, "dpbtrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        double ab[1] = {2.0};
        int ldab = 1;
        double b[1] = {8.0};
        int ldb = 1;
        int info = -1;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpbtrs solve info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0E-12, "dpbtrs solution");
    }

    TEST_CASE("nrhs=0 quick return preserves right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 0;
        double ab[4] = {2.0, 1.0, 2.0, 0.0};
        int ldab = 2;
        double b[4] = {3.0, 4.0, 5.0, 6.0};
        int ldb = 2;
        int info = -1;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpbtrs nrhs=0 info");
        ASSERT_EQ_DBL(b[0], 3.0, 0.0, "dpbtrs nrhs=0 b0");
        ASSERT_EQ_DBL(b[1], 4.0, 0.0, "dpbtrs nrhs=0 b1");
        ASSERT_EQ_DBL(b[2], 5.0, 0.0, "dpbtrs nrhs=0 b2");
        ASSERT_EQ_DBL(b[3], 6.0, 0.0, "dpbtrs nrhs=0 b3");
    }

    TEST_CASE("2x2 lower-factor solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 2;
        double ab[4] = {2.0, 1.0, 2.0, 0.0};
        int ldab = 2;
        double b[4] = {8.0, 12.0, 14.0, 11.0};
        int ldb = 2;
        int info = -1;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpbtrs lower 2x2 info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dpbtrs lower rhs0 x0");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dpbtrs lower rhs0 x1");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0E-12, "dpbtrs lower rhs1 x0");
        ASSERT_EQ_DBL(b[3], 1.0, 1.0E-12, "dpbtrs lower rhs1 x1");
    }

    TEST_CASE("2x2 upper-factor solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 2;
        double ab[4] = {0.0, 2.0, 1.0, 2.0};
        int ldab = 2;
        double b[4] = {8.0, 12.0, 14.0, 11.0};
        int ldb = 2;
        int info = -1;

        dpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpbtrs upper 2x2 info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dpbtrs upper rhs0 x0");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dpbtrs upper rhs0 x1");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0E-12, "dpbtrs upper rhs1 x0");
        ASSERT_EQ_DBL(b[3], 1.0, 1.0E-12, "dpbtrs upper rhs1 x1");
    }
}

int main(void) {
    srand(42);
    test_dpbtrs_basic();
    print_test_summary("dpbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
