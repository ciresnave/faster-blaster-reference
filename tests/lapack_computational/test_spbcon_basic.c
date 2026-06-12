/* Test for spbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spbcon_basic(void) {
    TEST_SUITE("spbcon_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        float ab[1] = {NAN};
        int ldab = 1;
        float anorm = 7.0F;
        float rcond = INFINITY;
        float work[1] = {-0.0F};
        int iwork[1] = {17};
        int info = -123;
        const float expected_ab[1] = {NAN};
        const float expected_work[1] = {-0.0F};
        const int expected_iwork[1] = {17};

        spbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "spbcon n=0 info");
        ASSERT_TRUE(isinf(rcond), "spbcon n=0 leaves rcond");
        ASSERT_TRUE(compare_float_array_ieee(ab, expected_ab, 1, 0.0F), "spbcon preserves ab");
        ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "spbcon preserves work");
        ASSERT_TRUE(iwork[0] == expected_iwork[0], "spbcon preserves iwork");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        int iwork[1] = {0};
        float ab[1] = {2.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        spbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spbcon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "spbcon rcond");
    }

    TEST_CASE("rejects negative KD");
    {
        char uplo = 'L';
        int n = 2;
        int kd = -1;
        int ldab = 1;
        int info = 0;
        int iwork[2] = {0, 0};
        float ab[2] = {2.0F, 3.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "spbcon invalid kd info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "spbcon invalid kd rcond reset");
    }

    TEST_CASE("nonpositive ANORM leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        float ab[4] = {4.0F, 0.25F, 9.0F, 0.5F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spbcon nonpositive anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "spbcon nonpositive anorm rcond");
    }

    TEST_CASE("upper-band storage reads the diagonal from row KD");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        float ab[6] = {0.25F, 4.0F, 0.5F, 9.0F, 1.5F, 16.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        spbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spbcon upper info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "spbcon upper rcond");
    }

    TEST_CASE("nonpositive diagonal returns zero reciprocal condition number");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        float ab[6] = {0.25F, 4.0F, 0.5F, 0.0F, 1.5F, 16.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        spbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spbcon nonpositive diagonal info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "spbcon nonpositive diagonal rcond");
    }
}

int main(void) {
    srand(42);
    test_spbcon_basic();
    print_test_summary("spbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
