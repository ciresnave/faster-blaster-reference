/* Focused tests for claqsb_ */
#include "../test_common.h"

extern void claqsb_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *s, float *scond, float *amax,
                    char *equed);

static void test_claqsb_basic(void) {
    TEST_SUITE("claqsb_ basic");

    TEST_CASE("Upper-band storage scales complex entries");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[4] = {0.0F + (0.0F * _Complex_I), 1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                                2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsb upper equed");
        ASSERT_EQ_FLT(crealf(ab[1]), 4.0F, 1.0e-5F, "claqsb upper diag0 real");
        ASSERT_EQ_FLT(cimagf(ab[1]), 40.0F, 1.0e-5F, "claqsb upper diag0 imag");
        ASSERT_EQ_FLT(crealf(ab[2]), 42.0F, 1.0e-5F, "claqsb upper offdiag real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 420.0F, 1.0e-4F, "claqsb upper offdiag imag");
        ASSERT_EQ_FLT(crealf(ab[3]), 18.0F, 1.0e-5F, "claqsb upper diag1 real");
        ASSERT_EQ_FLT(cimagf(ab[3]), 180.0F, 1.0e-4F, "claqsb upper diag1 imag");
    }

    TEST_CASE("Lower-band storage scales complex entries");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[4] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsb lower equed");
        ASSERT_EQ_FLT(crealf(ab[0]), 4.0F, 1.0e-5F, "claqsb lower diag0 real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 40.0F, 1.0e-5F, "claqsb lower diag0 imag");
        ASSERT_EQ_FLT(crealf(ab[1]), 42.0F, 1.0e-5F, "claqsb lower offdiag real");
        ASSERT_EQ_FLT(cimagf(ab[1]), 420.0F, 1.0e-4F, "claqsb lower offdiag imag");
        ASSERT_EQ_FLT(crealf(ab[2]), 18.0F, 1.0e-5F, "claqsb lower diag1 real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 180.0F, 1.0e-4F, "claqsb lower diag1 imag");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[4] = {0.0F + (0.0F * _Complex_I), 1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                                2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.5F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsb no-op equed");
        ASSERT_EQ_FLT(crealf(ab[2]), 7.0F, 1.0e-5F, "claqsb no-op offdiag real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 70.0F, 1.0e-5F, "claqsb no-op offdiag imag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[4] = {0.0F + (0.0F * _Complex_I), 1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                                2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsb amax equed");
        ASSERT_EQ_FLT(crealf(ab[2]), 42.0F, 1.0e-5F, "claqsb amax offdiag real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 420.0F, 1.0e-4F, "claqsb amax offdiag imag");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[1] = {9.0F + (3.0F * _Complex_I)};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsb quick return equed");
        ASSERT_EQ_FLT(crealf(ab[0]), 9.0F, 1.0e-5F, "claqsb quick return real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 3.0F, 1.0e-5F, "claqsb quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqsb_basic();
    print_test_summary("claqsb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
