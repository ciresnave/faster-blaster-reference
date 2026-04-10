/* Focused tests for slaqsb_ */
#include "../test_common.h"

extern void slaqsb_(char *uplo, int *n, int *kd, float *ab, int *ldab, float *s, float *scond, float *amax,
                    char *equed);

static void test_slaqsb_basic(void) {
    TEST_SUITE("slaqsb_ basic");

    TEST_CASE("Upper-band storage scales in place");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        float ab[6] = {0.0F, 1.0F, 7.0F, 2.0F, 11.0F, 3.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 11.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsb upper equed");
        ASSERT_EQ_FLT(ab[1], 4.0F, 1.0e-5F, "slaqsb upper a00");
        ASSERT_EQ_FLT(ab[2], 42.0F, 1.0e-5F, "slaqsb upper a01");
        ASSERT_EQ_FLT(ab[3], 18.0F, 1.0e-5F, "slaqsb upper a11");
        ASSERT_EQ_FLT(ab[4], 165.0F, 1.0e-5F, "slaqsb upper a12");
        ASSERT_EQ_FLT(ab[5], 75.0F, 1.0e-5F, "slaqsb upper a22");
    }

    TEST_CASE("Lower-band storage scales in place");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        float ab[6] = {1.0F, 7.0F, 2.0F, 11.0F, 3.0F, 0.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 11.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsb lower equed");
        ASSERT_EQ_FLT(ab[0], 4.0F, 1.0e-5F, "slaqsb lower a00");
        ASSERT_EQ_FLT(ab[1], 42.0F, 1.0e-5F, "slaqsb lower a10");
        ASSERT_EQ_FLT(ab[2], 18.0F, 1.0e-5F, "slaqsb lower a11");
        ASSERT_EQ_FLT(ab[3], 165.0F, 1.0e-5F, "slaqsb lower a21");
        ASSERT_EQ_FLT(ab[4], 75.0F, 1.0e-5F, "slaqsb lower a22");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float ab[4] = {0.0F, 1.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.5F;
        float amax = 7.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsb no-op equed");
        ASSERT_EQ_FLT(ab[1], 1.0F, 1.0e-5F, "slaqsb no-op diag0");
        ASSERT_EQ_FLT(ab[2], 7.0F, 1.0e-5F, "slaqsb no-op offdiag");
        ASSERT_EQ_FLT(ab[3], 2.0F, 1.0e-5F, "slaqsb no-op diag1");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float ab[4] = {0.0F, 1.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsb amax equed");
        ASSERT_EQ_FLT(ab[1], 4.0F, 1.0e-5F, "slaqsb amax diag0");
        ASSERT_EQ_FLT(ab[2], 42.0F, 1.0e-5F, "slaqsb amax offdiag");
        ASSERT_EQ_FLT(ab[3], 18.0F, 1.0e-5F, "slaqsb amax diag1");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int kd = 1;
        int ldab = 2;
        float ab[1] = {9.0F};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsb quick return equed");
        ASSERT_EQ_FLT(ab[0], 9.0F, 1.0e-5F, "slaqsb quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqsb_basic();
    print_test_summary("slaqsb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
