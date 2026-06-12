/* Focused tests for slaqsy2_ */
#include "../test_common.h"

extern void slaqsy2_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_slaqsy2_basic(void) {
    TEST_SUITE("slaqsy2_ basic");

    TEST_CASE("Upper storage scales only the stored triangle");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        float a[9] = {1.0F, -9.0F, -8.0F, 7.0F, 2.0F, -7.0F, 11.0F, 13.0F, 3.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsy2_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy2 upper equed");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "slaqsy2 upper a00");
        ASSERT_EQ_FLT(a[3], 42.0F, 1.0e-5F, "slaqsy2 upper a01");
        ASSERT_EQ_FLT(a[4], 18.0F, 1.0e-5F, "slaqsy2 upper a11");
        ASSERT_EQ_FLT(a[6], 110.0F, 1.0e-5F, "slaqsy2 upper a02");
        ASSERT_EQ_FLT(a[7], 195.0F, 1.0e-5F, "slaqsy2 upper a12");
        ASSERT_EQ_FLT(a[8], 75.0F, 1.0e-5F, "slaqsy2 upper a22");
        ASSERT_EQ_FLT(a[1], -9.0F, 1.0e-5F, "slaqsy2 upper leaves lower entry");
    }

    TEST_CASE("Lower storage scales only the stored triangle");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        float a[9] = {1.0F, 7.0F, 11.0F, -9.0F, 2.0F, 13.0F, -8.0F, -7.0F, 3.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsy2_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy2 lower equed");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "slaqsy2 lower a00");
        ASSERT_EQ_FLT(a[1], 42.0F, 1.0e-5F, "slaqsy2 lower a10");
        ASSERT_EQ_FLT(a[2], 110.0F, 1.0e-5F, "slaqsy2 lower a20");
        ASSERT_EQ_FLT(a[4], 18.0F, 1.0e-5F, "slaqsy2 lower a11");
        ASSERT_EQ_FLT(a[5], 195.0F, 1.0e-5F, "slaqsy2 lower a21");
        ASSERT_EQ_FLT(a[8], 75.0F, 1.0e-5F, "slaqsy2 lower a22");
        ASSERT_EQ_FLT(a[3], -9.0F, 1.0e-5F, "slaqsy2 lower leaves upper entry");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, -3.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.5F;
        float amax = 7.0F;
        char equed = '?';

        slaqsy2_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsy2 no-op equed");
        ASSERT_EQ_FLT(a[2], 7.0F, 1.0e-5F, "slaqsy2 no-op value");
    }

    TEST_CASE("Quick return leaves matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        float a[1] = {9.0F};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        slaqsy2_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsy2 quick return equed");
        ASSERT_EQ_FLT(a[0], 9.0F, 1.0e-5F, "slaqsy2 quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqsy2_basic();
    print_test_summary("slaqsy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
