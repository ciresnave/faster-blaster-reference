/* Test for spbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spbequ_basic(void) {
    TEST_SUITE("spbequ_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        float ab[1] = {NAN};
        int ldab = 1;
        float s[1] = {INFINITY};
        float scond = INFINITY;
        float amax = -0.0F;
        int info = -123;
        const float expected_ab[1] = {NAN};
        const float expected_s[1] = {INFINITY};

        spbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "spbequ n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(ab, expected_ab, 1, 0.0F), "spbequ preserves ab");
        ASSERT_TRUE(compare_float_array_ieee(s, expected_s, 1, 0.0F), "spbequ preserves s");
        ASSERT_TRUE(isinf(scond), "spbequ leaves scond");
        ASSERT_EQ_FLT(amax, -0.0F, 0.0F, "spbequ leaves amax");
    }

    TEST_CASE("1x1 diagonal equilibration");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        float ab[1] = {4.0F};
        float s[1] = {0.0F};
        float scond = -1.0F;
        float amax = -1.0F;

        spbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "spbequ info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0E-7F, "spbequ scale");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0E-7F, "spbequ scond");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0E-7F, "spbequ amax");
    }

    TEST_CASE("rejects invalid KD and LDAB");
    {
        char uplo = 'L';
        int n = 2;
        int kd = -1;
        int ldab = 1;
        int info = 0;
        float ab[2] = {4.0F, 9.0F};
        float s[2] = {0.0F, 0.0F};
        float scond = -1.0F;
        float amax = -1.0F;

        spbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);
        ASSERT_EQ_INT(-3, info, "spbequ invalid kd info");

        kd = 1;
        ldab = 1;
        info = 0;
        spbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);
        ASSERT_EQ_INT(-5, info, "spbequ invalid ldab info");
    }

    TEST_CASE("upper-band storage reads the diagonal from row KD");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        float ab[6] = {0.25F, 4.0F, 0.5F, 9.0F, 1.5F, 16.0F};
        float s[3] = {0.0F, 0.0F, 0.0F};
        float scond = -1.0F;
        float amax = -1.0F;

        spbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "spbequ upper info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0E-7F, "spbequ upper s0");
        ASSERT_EQ_FLT(s[1], 0.33333334F, 1.0E-6F, "spbequ upper s1");
        ASSERT_EQ_FLT(s[2], 0.25F, 1.0E-7F, "spbequ upper s2");
        ASSERT_EQ_FLT(scond, 0.5F, 1.0E-6F, "spbequ upper scond");
        ASSERT_EQ_FLT(amax, 16.0F, 1.0E-7F, "spbequ upper amax");
    }

    TEST_CASE("reports the one-based column of a nonpositive diagonal");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        float ab[6] = {0.25F, 4.0F, 0.5F, 0.0F, 1.5F, 16.0F};
        float s[3] = {-1.0F, -1.0F, -1.0F};
        float scond = -1.0F;
        float amax = -1.0F;

        spbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "spbequ nonpositive diagonal info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0E-7F, "spbequ nonpositive diagonal first scale");
    }
}

int main(void) {
    srand(42);
    test_spbequ_basic();
    print_test_summary("spbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
