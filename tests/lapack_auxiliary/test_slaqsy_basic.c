/* Focused tests for slaqsy_ */
#include "../test_common.h"

extern void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_slaqsy_basic(void) {
    TEST_SUITE("slaqsy_ basic");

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

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy upper equed");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "slaqsy upper a00");
        ASSERT_EQ_FLT(a[3], 42.0F, 1.0e-5F, "slaqsy upper a01");
        ASSERT_EQ_FLT(a[4], 18.0F, 1.0e-5F, "slaqsy upper a11");
        ASSERT_EQ_FLT(a[6], 110.0F, 1.0e-5F, "slaqsy upper a02");
        ASSERT_EQ_FLT(a[7], 195.0F, 1.0e-5F, "slaqsy upper a12");
        ASSERT_EQ_FLT(a[8], 75.0F, 1.0e-5F, "slaqsy upper a22");
        ASSERT_EQ_FLT(a[1], -9.0F, 1.0e-5F, "slaqsy upper leaves lower entry");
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

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy lower equed");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "slaqsy lower a00");
        ASSERT_EQ_FLT(a[1], 42.0F, 1.0e-5F, "slaqsy lower a10");
        ASSERT_EQ_FLT(a[2], 110.0F, 1.0e-5F, "slaqsy lower a20");
        ASSERT_EQ_FLT(a[4], 18.0F, 1.0e-5F, "slaqsy lower a11");
        ASSERT_EQ_FLT(a[5], 195.0F, 1.0e-5F, "slaqsy lower a21");
        ASSERT_EQ_FLT(a[8], 75.0F, 1.0e-5F, "slaqsy lower a22");
        ASSERT_EQ_FLT(a[3], -9.0F, 1.0e-5F, "slaqsy lower leaves upper entry");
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

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsy no-op equed");
        ASSERT_EQ_FLT(a[2], 7.0F, 1.0e-5F, "slaqsy no-op value");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, -3.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy amax equed");
        ASSERT_EQ_FLT(a[2], 42.0F, 1.0e-5F, "slaqsy amax value");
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

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsy quick return equed");
        ASSERT_EQ_FLT(a[0], 9.0F, 1.0e-5F, "slaqsy quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqsy_basic();
    print_test_summary("slaqsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
