/* Tests for sgebal_ - single-precision matrix balancing */
#include "../test_common.h"
#include <math.h>

extern void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);

static void test_sgebal_basic(void) {
    TEST_SUITE("sgebal_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'B';
        int n = 0, lda = 1, ilo = -1, ihi = -1, info = -1;
        float scale[1] = {-1.0F};
        sgebal_(&job, &n, NULL, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "sgebal_: n=0 info");
        ASSERT_EQ_INT(1, ilo, "sgebal_: n=0 ilo");
        ASSERT_EQ_INT(0, ihi, "sgebal_: n=0 ihi");
    }

    TEST_CASE("job=N sets ilo=1 ihi=n scale=1");
    {
        char job = 'N';
        int n = 3, lda = 3, ilo = -1, ihi = -1, info = -1;
        float a[9] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float scale[3] = {-1.0F, -1.0F, -1.0F};
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "sgebal_: job=N info");
        ASSERT_EQ_INT(1, ilo, "sgebal_: job=N ilo");
        ASSERT_EQ_INT(3, ihi, "sgebal_: job=N ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "sgebal_: job=N scale[0]");
        ASSERT_EQ_FLT(1.0F, scale[1], 1.0e-6F, "sgebal_: job=N scale[1]");
        ASSERT_EQ_FLT(1.0F, scale[2], 1.0e-6F, "sgebal_: job=N scale[2]");
    }

    TEST_CASE("identity matrix stays balanced with job=S");
    {
        char job = 'S';
        int n = 3, lda = 3, ilo = -1, ihi = -1, info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float scale[3] = {-1.0F, -1.0F, -1.0F};
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "sgebal_: identity info");
        ASSERT_EQ_FLT(1.0F, a[0], 1.0e-6F, "sgebal_: identity A(0,0)");
        ASSERT_EQ_FLT(1.0F, a[4], 1.0e-6F, "sgebal_: identity A(1,1)");
        ASSERT_EQ_FLT(1.0F, a[8], 1.0e-6F, "sgebal_: identity A(2,2)");
    }

    TEST_CASE("imbalanced matrix gets scaled with job=S");
    {
        char job = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        float a[4] = {1.0F, 0.001F, 1000.0F, 1.0F};
        float scale[2] = {0.0F, 0.0F};
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "sgebal_: imbalanced info");
        /* Scale factors should be non-trivial for an imbalanced matrix */
        int any_nontrivial = (fabsf(scale[0] - 1.0F) > 1.0e-6F) || (fabsf(scale[1] - 1.0F) > 1.0e-6F);
        ASSERT_TRUE(any_nontrivial, "sgebal_: at least one scale != 1");
    }

    TEST_CASE("n=1 trivial case with job=B");
    {
        char job = 'B';
        int n = 1, lda = 1, ilo = -1, ihi = -1, info = -1;
        float a[1] = {42.0F};
        float scale[1] = {-1.0F};
        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "sgebal_: n=1 info");
        ASSERT_EQ_INT(1, ilo, "sgebal_: n=1 ilo");
        ASSERT_EQ_INT(1, ihi, "sgebal_: n=1 ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "sgebal_: n=1 scale");
        ASSERT_EQ_FLT(42.0F, a[0], 1.0e-6F, "sgebal_: n=1 diagonal preserved");
    }
}

int main(void) {
    srand(42);
    test_sgebal_basic();
    print_test_summary("sgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
