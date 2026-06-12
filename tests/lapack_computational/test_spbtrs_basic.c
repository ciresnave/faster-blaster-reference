/* Test for spbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spbtrs_basic(void) {
    TEST_SUITE("spbtrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int nrhs = 1;
        float ab[1] = {NAN};
        int ldab = 1;
        float b[1] = {INFINITY};
        int ldb = 1;
        int info = -123;
        const float expected_ab[1] = {NAN};
        const float expected_b[1] = {INFINITY};
        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "spbtrs_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(ab, expected_ab, 1, 0.0F), "spbtrs_ preserves AB");
        ASSERT_TRUE(compare_float_array_ieee(b, expected_b, 1, 0.0F), "spbtrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        float ab[1] = {2.0F};
        int ldab = 1;
        float b[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "spbtrs invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        int nrhs = 1;
        float ab[1] = {2.0F};
        int ldab = 1;
        float b[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "spbtrs negative kd info");
    }

    TEST_CASE("negative n and nrhs report argument errors");
    {
        char uplo = 'L';
        int n = -1;
        int kd = 0;
        int nrhs = 1;
        float ab[1] = {2.0F};
        int ldab = 1;
        float b[1] = {8.0F};
        int ldb = 1;
        int info = 0;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "spbtrs negative n info");

        n = 1;
        nrhs = -1;
        info = 0;
        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_EQ_INT(-4, info, "spbtrs negative nrhs info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        float ab[2] = {2.0F, 0.5F};
        int ldab = 1;
        float b[2] = {8.0F, 3.0F};
        int ldb = 2;
        int info = 0;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "spbtrs short ldab info");
    }

    TEST_CASE("short right-hand-side leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        float ab[4] = {2.0F, 0.5F, 3.0F, 0.0F};
        int ldab = 2;
        float b[2] = {8.0F, 3.0F};
        int ldb = 1;
        int info = 0;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-8, info, "spbtrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        float ab[1] = {2.0F};
        int ldab = 1;
        float b[1] = {8.0F};
        int ldb = 1;
        int info = -1;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spbtrs solve info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0E-6F, "spbtrs solution");
    }

    TEST_CASE("nrhs=0 quick return preserves right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 0;
        float ab[4] = {2.0F, 1.0F, 2.0F, 0.0F};
        int ldab = 2;
        float b[4] = {3.0F, 4.0F, 5.0F, 6.0F};
        int ldb = 2;
        int info = -1;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spbtrs nrhs=0 info");
        ASSERT_EQ_FLT(b[0], 3.0F, 0.0F, "spbtrs nrhs=0 b0");
        ASSERT_EQ_FLT(b[1], 4.0F, 0.0F, "spbtrs nrhs=0 b1");
        ASSERT_EQ_FLT(b[2], 5.0F, 0.0F, "spbtrs nrhs=0 b2");
        ASSERT_EQ_FLT(b[3], 6.0F, 0.0F, "spbtrs nrhs=0 b3");
    }

    TEST_CASE("2x2 lower-factor solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 2;
        float ab[4] = {2.0F, 1.0F, 2.0F, 0.0F};
        int ldab = 2;
        float b[4] = {8.0F, 12.0F, 14.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spbtrs lower 2x2 info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-6F, "spbtrs lower rhs0 x0");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-6F, "spbtrs lower rhs0 x1");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0E-6F, "spbtrs lower rhs1 x0");
        ASSERT_EQ_FLT(b[3], 1.0F, 1.0E-6F, "spbtrs lower rhs1 x1");
    }

    TEST_CASE("2x2 upper-factor solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 2;
        float ab[4] = {0.0F, 2.0F, 1.0F, 2.0F};
        int ldab = 2;
        float b[4] = {8.0F, 12.0F, 14.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        spbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spbtrs upper 2x2 info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-6F, "spbtrs upper rhs0 x0");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-6F, "spbtrs upper rhs0 x1");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0E-6F, "spbtrs upper rhs1 x0");
        ASSERT_EQ_FLT(b[3], 1.0F, 1.0E-6F, "spbtrs upper rhs1 x1");
    }
}

int main(void) {
    srand(42);
    test_spbtrs_basic();
    print_test_summary("spbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
