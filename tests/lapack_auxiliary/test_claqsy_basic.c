/* Focused tests for claqsy_ */
#include "../test_common.h"

extern void claqsy_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_claqsy_basic(void) {
    TEST_SUITE("claqsy_ basic");

    TEST_CASE("Upper storage scales complex entries with real factors");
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

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy upper equed");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "claqsy upper a00 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 40.0F, 1.0e-5F, "claqsy upper a00 imag");
        ASSERT_EQ_FLT(crealf(a[2]), 42.0F, 1.0e-5F, "claqsy upper a01 real");
        ASSERT_EQ_FLT(cimagf(a[2]), 420.0F, 1.0e-4F, "claqsy upper a01 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 18.0F, 1.0e-5F, "claqsy upper a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 180.0F, 1.0e-4F, "claqsy upper a11 imag");
        ASSERT_EQ_FLT(crealf(a[1]), -3.0F, 1.0e-5F, "claqsy upper leaves lower real");
    }

    TEST_CASE("Lower storage scales complex entries with real factors");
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

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy lower equed");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "claqsy lower a00 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 40.0F, 1.0e-5F, "claqsy lower a00 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 42.0F, 1.0e-5F, "claqsy lower a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), 420.0F, 1.0e-4F, "claqsy lower a10 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 18.0F, 1.0e-5F, "claqsy lower a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 180.0F, 1.0e-4F, "claqsy lower a11 imag");
        ASSERT_EQ_FLT(crealf(a[2]), -3.0F, 1.0e-5F, "claqsy lower leaves upper real");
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

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsy no-op equed");
        ASSERT_EQ_FLT(crealf(a[2]), 7.0F, 1.0e-5F, "claqsy no-op real");
        ASSERT_EQ_FLT(cimagf(a[2]), 70.0F, 1.0e-5F, "claqsy no-op imag");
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

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy amax equed");
        ASSERT_EQ_FLT(crealf(a[2]), 42.0F, 1.0e-5F, "claqsy amax real");
        ASSERT_EQ_FLT(cimagf(a[2]), 420.0F, 1.0e-4F, "claqsy amax imag");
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

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsy quick return equed");
        ASSERT_EQ_FLT(crealf(a[0]), 9.0F, 1.0e-5F, "claqsy quick return real");
        ASSERT_EQ_FLT(cimagf(a[0]), 3.0F, 1.0e-5F, "claqsy quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqsy_basic();
    print_test_summary("claqsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
