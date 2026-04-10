/* Focused tests for claqhe_ */
#include "../test_common.h"

extern void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_claqhe_basic(void) {
    TEST_SUITE("claqhe_ basic");

    TEST_CASE("Upper Hermitian scaling forces diagonal real");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0F + (10.0F * _Complex_I), -3.0F + (1.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                               2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe upper equed");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "claqhe upper d0 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "claqhe upper d0 imag");
        ASSERT_EQ_FLT(crealf(a[2]), 42.0F, 1.0e-5F, "claqhe upper offdiag real");
        ASSERT_EQ_FLT(cimagf(a[2]), 420.0F, 1.0e-4F, "claqhe upper offdiag imag");
        ASSERT_EQ_FLT(crealf(a[3]), 18.0F, 1.0e-5F, "claqhe upper d1 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0F, 1.0e-5F, "claqhe upper d1 imag");
        ASSERT_EQ_FLT(crealf(a[1]), -3.0F, 1.0e-5F, "claqhe upper leaves lower entry");
    }

    TEST_CASE("Lower Hermitian scaling forces diagonal real");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), -3.0F + (1.0F * _Complex_I),
                               2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe lower equed");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "claqhe lower d0 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "claqhe lower d0 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 42.0F, 1.0e-5F, "claqhe lower offdiag real");
        ASSERT_EQ_FLT(cimagf(a[1]), 420.0F, 1.0e-4F, "claqhe lower offdiag imag");
        ASSERT_EQ_FLT(crealf(a[3]), 18.0F, 1.0e-5F, "claqhe lower d1 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0F, 1.0e-5F, "claqhe lower d1 imag");
        ASSERT_EQ_FLT(crealf(a[2]), -3.0F, 1.0e-5F, "claqhe lower leaves upper entry");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0F + (10.0F * _Complex_I), -3.0F + (1.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                               2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.5F;
        float amax = 70.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhe no-op equed");
        ASSERT_EQ_FLT(cimagf(a[0]), 10.0F, 1.0e-5F, "claqhe no-op diagonal imag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0F + (10.0F * _Complex_I), -3.0F + (1.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                               2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe amax equed");
        ASSERT_EQ_FLT(crealf(a[2]), 42.0F, 1.0e-5F, "claqhe amax offdiag real");
    }

    TEST_CASE("Quick return leaves matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        float _Complex a[1] = {9.0F + (3.0F * _Complex_I)};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhe quick return equed");
        ASSERT_EQ_FLT(crealf(a[0]), 9.0F, 1.0e-5F, "claqhe quick return real");
        ASSERT_EQ_FLT(cimagf(a[0]), 3.0F, 1.0e-5F, "claqhe quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqhe_basic();
    print_test_summary("claqhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
