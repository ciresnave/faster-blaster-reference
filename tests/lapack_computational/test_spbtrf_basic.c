/* Test for spbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spbtrf_basic(void) {
    TEST_SUITE("spbtrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        float ab[1] = {NAN};
        int ldab = 1;
        int info = -123;
        const float expected_ab[1] = {NAN};

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_TRUE(info == 0, "spbtrf_ info for n=0");
        ASSERT_TRUE(compare_float_array_ieee(ab, expected_ab, 1, 0.0F), "spbtrf_ preserves AB");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        float ab[1] = {4.0F};
        int ldab = 1;
        int info = 0;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-1, info, "spbtrf invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        float ab[1] = {4.0F};
        int ldab = 1;
        int info = 0;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-3, info, "spbtrf negative kd info");
    }

    TEST_CASE("negative n reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int kd = 0;
        float ab[1] = {4.0F};
        int ldab = 1;
        int info = 0;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-2, info, "spbtrf negative n info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        float ab[2] = {4.0F, 1.0F};
        int ldab = 1;
        int info = 0;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-5, info, "spbtrf short ldab info");
    }

    TEST_CASE("non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        float ab[1] = {0.0F};
        int ldab = 1;
        int info = 0;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(1, info, "spbtrf non positive definite info");
    }

    TEST_CASE("1x1 lower-factor factorization returns expected root");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        float ab[1] = {4.0F};
        int ldab = 1;
        int info = -1;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "spbtrf factor info");
        ASSERT_EQ_FLT(ab[0], 2.0F, 1.0E-6F, "spbtrf factor value");
    }

    TEST_CASE("2x2 lower-band factorization scales the subdiagonal and updates the trailing pivot");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float ab[4] = {4.0F, 2.0F, 5.0F, 99.0F};
        int info = -1;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "spbtrf lower 2x2 info");
        ASSERT_EQ_FLT(ab[0], 2.0F, 1.0E-6F, "spbtrf lower 2x2 d0");
        ASSERT_EQ_FLT(ab[1], 1.0F, 1.0E-6F, "spbtrf lower 2x2 subdiag");
        ASSERT_EQ_FLT(ab[2], 2.0F, 1.0E-6F, "spbtrf lower 2x2 d1");
        ASSERT_EQ_FLT(ab[3], 99.0F, 0.0F, "spbtrf lower 2x2 padding preserved");
    }

    TEST_CASE("2x2 upper-band factorization scales the superdiagonal and updates the trailing pivot");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float ab[4] = {77.0F, 4.0F, 2.0F, 5.0F};
        int info = -1;

        spbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "spbtrf upper 2x2 info");
        ASSERT_EQ_FLT(ab[0], 77.0F, 0.0F, "spbtrf upper 2x2 padding preserved");
        ASSERT_EQ_FLT(ab[1], 2.0F, 1.0E-6F, "spbtrf upper 2x2 d0");
        ASSERT_EQ_FLT(ab[2], 1.0F, 1.0E-6F, "spbtrf upper 2x2 superdiag");
        ASSERT_EQ_FLT(ab[3], 2.0F, 1.0E-6F, "spbtrf upper 2x2 d1");
    }
}

int main(void) {
    srand(42);
    test_spbtrf_basic();
    print_test_summary("spbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
