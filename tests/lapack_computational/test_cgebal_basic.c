/* Tests for cgebal_ - complex single-precision matrix balancing */
#include "../test_common.h"
#include <math.h>

extern void cgebal_(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);

static void test_cgebal_basic(void) {
    TEST_SUITE("cgebal_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'B';
        int n = 0, lda = 1, ilo = -1, ihi = -1, info = -1;
        float scale[1] = {-1.0F};
        cgebal_(&job, &n, NULL, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "cgebal_: n=0 info");
        ASSERT_EQ_INT(1, ilo, "cgebal_: n=0 ilo");
        ASSERT_EQ_INT(0, ihi, "cgebal_: n=0 ihi");
    }

    TEST_CASE("job=N sets ilo=1 ihi=n scale=1");
    {
        char job = 'N';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        float _Complex a[4] = {(1.0F + 0.0F * _Complex_I), (2.0F + 0.0F * _Complex_I), (3.0F + 0.0F * _Complex_I),
                               (4.0F + 0.0F * _Complex_I)};
        float scale[2] = {-1.0F, -1.0F};
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "cgebal_: job=N info");
        ASSERT_EQ_INT(1, ilo, "cgebal_: job=N ilo");
        ASSERT_EQ_INT(2, ihi, "cgebal_: job=N ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "cgebal_: job=N scale[0]");
        ASSERT_EQ_FLT(1.0F, scale[1], 1.0e-6F, "cgebal_: job=N scale[1]");
    }

    TEST_CASE("complex identity stays balanced with job=S");
    {
        char job = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        float _Complex a[4] = {(1.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I),
                               (1.0F + 0.0F * _Complex_I)};
        float scale[2] = {-1.0F, -1.0F};
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "cgebal_: identity info");
        ASSERT_EQ_FLT(1.0F, __real__ a[0], 1.0e-6F, "cgebal_: identity A(0,0) real");
        ASSERT_EQ_FLT(1.0F, __real__ a[3], 1.0e-6F, "cgebal_: identity A(1,1) real");
    }

    TEST_CASE("imbalanced complex matrix gets scaled with job=S");
    {
        char job = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        float _Complex a[4] = {(1.0F + 0.0F * _Complex_I), (0.0F + 0.001F * _Complex_I), (0.0F + 1000.0F * _Complex_I),
                               (1.0F + 0.0F * _Complex_I)};
        float scale[2] = {0.0F, 0.0F};
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "cgebal_: imbalanced info");
        /* Scale factors should be non-trivial for an imbalanced matrix */
        int any_nontrivial = (fabsf(scale[0] - 1.0F) > 1.0e-6F) || (fabsf(scale[1] - 1.0F) > 1.0e-6F);
        ASSERT_TRUE(any_nontrivial, "cgebal_: at least one scale != 1");
    }

    TEST_CASE("n=1 trivial case with job=B");
    {
        char job = 'B';
        int n = 1, lda = 1, ilo = -1, ihi = -1, info = -1;
        float _Complex a[1] = {(42.0F + 7.0F * _Complex_I)};
        float scale[1] = {-1.0F};
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "cgebal_: n=1 info");
        ASSERT_EQ_INT(1, ilo, "cgebal_: n=1 ilo");
        ASSERT_EQ_INT(1, ihi, "cgebal_: n=1 ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "cgebal_: n=1 scale");
    }
}

int main(void) {
    srand(42);
    test_cgebal_basic();
    print_test_summary("cgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
