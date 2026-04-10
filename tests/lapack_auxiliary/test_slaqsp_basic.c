/* Focused tests for slaqsp_ */
#include "../test_common.h"

extern void slaqsp_(char *uplo, int *n, float *ap, float *s, float *scond, float *amax, char *equed);

static void test_slaqsp_basic(void) {
    TEST_SUITE("slaqsp_ basic");

    TEST_CASE("Upper packed storage scales in place");
    {
        char uplo = 'U';
        int n = 3;
        float ap[6] = {1.0F, 7.0F, 2.0F, 11.0F, 13.0F, 3.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp upper equed");
        ASSERT_EQ_FLT(ap[0], 4.0F, 1.0e-5F, "slaqsp upper a00");
        ASSERT_EQ_FLT(ap[1], 42.0F, 1.0e-5F, "slaqsp upper a01");
        ASSERT_EQ_FLT(ap[2], 18.0F, 1.0e-5F, "slaqsp upper a11");
        ASSERT_EQ_FLT(ap[3], 110.0F, 1.0e-5F, "slaqsp upper a02");
        ASSERT_EQ_FLT(ap[4], 195.0F, 1.0e-5F, "slaqsp upper a12");
        ASSERT_EQ_FLT(ap[5], 75.0F, 1.0e-5F, "slaqsp upper a22");
    }

    TEST_CASE("Lower packed storage scales in place");
    {
        char uplo = 'L';
        int n = 3;
        float ap[6] = {1.0F, 7.0F, 11.0F, 2.0F, 13.0F, 3.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp lower equed");
        ASSERT_EQ_FLT(ap[0], 4.0F, 1.0e-5F, "slaqsp lower a00");
        ASSERT_EQ_FLT(ap[1], 42.0F, 1.0e-5F, "slaqsp lower a10");
        ASSERT_EQ_FLT(ap[2], 110.0F, 1.0e-5F, "slaqsp lower a20");
        ASSERT_EQ_FLT(ap[3], 18.0F, 1.0e-5F, "slaqsp lower a11");
        ASSERT_EQ_FLT(ap[4], 195.0F, 1.0e-5F, "slaqsp lower a21");
        ASSERT_EQ_FLT(ap[5], 75.0F, 1.0e-5F, "slaqsp lower a22");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        float ap[3] = {1.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.5F;
        float amax = 7.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsp no-op equed");
        ASSERT_EQ_FLT(ap[1], 7.0F, 1.0e-5F, "slaqsp no-op offdiag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        float ap[3] = {1.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp amax equed");
        ASSERT_EQ_FLT(ap[1], 42.0F, 1.0e-5F, "slaqsp amax offdiag");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        float ap[1] = {9.0F};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsp quick return equed");
        ASSERT_EQ_FLT(ap[0], 9.0F, 1.0e-5F, "slaqsp quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqsp_basic();
    print_test_summary("slaqsp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
