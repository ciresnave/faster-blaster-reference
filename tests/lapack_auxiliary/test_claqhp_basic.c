/* Focused tests for claqhp_ */
#include "../test_common.h"

extern void claqhp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);

static void test_claqhp_basic(void) {
    TEST_SUITE("claqhp_ basic");

    TEST_CASE("Upper packed Hermitian scaling forces a real diagonal");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp upper equed");
        ASSERT_EQ_FLT(crealf(ap[0]), 4.0F, 1.0e-5F, "claqhp upper d0 real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "claqhp upper d0 imag");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqhp upper offdiag real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqhp upper offdiag imag");
        ASSERT_EQ_FLT(crealf(ap[2]), 18.0F, 1.0e-5F, "claqhp upper d1 real");
        ASSERT_EQ_FLT(cimagf(ap[2]), 0.0F, 1.0e-5F, "claqhp upper d1 imag");
    }

    TEST_CASE("Lower packed Hermitian scaling forces a real diagonal");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp lower equed");
        ASSERT_EQ_FLT(crealf(ap[0]), 4.0F, 1.0e-5F, "claqhp lower d0 real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "claqhp lower d0 imag");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqhp lower offdiag real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqhp lower offdiag imag");
        ASSERT_EQ_FLT(crealf(ap[2]), 18.0F, 1.0e-5F, "claqhp lower d1 real");
        ASSERT_EQ_FLT(cimagf(ap[2]), 0.0F, 1.0e-5F, "claqhp lower d1 imag");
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

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhp no-op equed");
        ASSERT_EQ_FLT(cimagf(ap[0]), 10.0F, 1.0e-5F, "claqhp no-op diagonal imag");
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

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp amax equed");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqhp amax offdiag real");
    }

    TEST_CASE("Quick return leaves packed storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        float _Complex ap[1] = {9.0F + (3.0F * _Complex_I)};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhp quick return equed");
        ASSERT_EQ_FLT(crealf(ap[0]), 9.0F, 1.0e-5F, "claqhp quick return real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 3.0F, 1.0e-5F, "claqhp quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqhp_basic();
    print_test_summary("claqhp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
