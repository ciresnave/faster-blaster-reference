/* Focused tests for claqsp_ */
#include "../test_common.h"

extern void claqsp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);

static void test_claqsp_basic(void) {
    TEST_SUITE("claqsp_ basic");

    TEST_CASE("Upper packed storage scales complex entries");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp upper equed");
        ASSERT_EQ_FLT(crealf(ap[0]), 4.0F, 1.0e-5F, "claqsp upper a00 real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 40.0F, 1.0e-5F, "claqsp upper a00 imag");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqsp upper a01 real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqsp upper a01 imag");
        ASSERT_EQ_FLT(crealf(ap[2]), 18.0F, 1.0e-5F, "claqsp upper a11 real");
        ASSERT_EQ_FLT(cimagf(ap[2]), 180.0F, 1.0e-4F, "claqsp upper a11 imag");
    }

    TEST_CASE("Lower packed storage scales complex entries");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp lower equed");
        ASSERT_EQ_FLT(crealf(ap[0]), 4.0F, 1.0e-5F, "claqsp lower a00 real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 40.0F, 1.0e-5F, "claqsp lower a00 imag");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqsp lower a10 real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqsp lower a10 imag");
        ASSERT_EQ_FLT(crealf(ap[2]), 18.0F, 1.0e-5F, "claqsp lower a11 real");
        ASSERT_EQ_FLT(cimagf(ap[2]), 180.0F, 1.0e-4F, "claqsp lower a11 imag");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.5F;
        float amax = 70.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsp no-op equed");
        ASSERT_EQ_FLT(crealf(ap[1]), 7.0F, 1.0e-5F, "claqsp no-op a01 real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 70.0F, 1.0e-5F, "claqsp no-op a01 imag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp amax equed");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqsp amax a01 real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqsp amax a01 imag");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        float _Complex ap[1] = {9.0F + (3.0F * _Complex_I)};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsp quick return equed");
        ASSERT_EQ_FLT(crealf(ap[0]), 9.0F, 1.0e-5F, "claqsp quick return real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 3.0F, 1.0e-5F, "claqsp quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqsp_basic();
    print_test_summary("claqsp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
