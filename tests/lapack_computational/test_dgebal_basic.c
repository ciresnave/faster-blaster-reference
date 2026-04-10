/* Tests for dgebal_ - double-precision matrix balancing */
#include "../test_common.h"
#include <math.h>

extern void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);

static void test_dgebal_basic(void) {
    TEST_SUITE("dgebal_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'B';
        int n = 0, lda = 1, ilo = -1, ihi = -1, info = -1;
        double scale[1] = {-1.0};
        dgebal_(&job, &n, NULL, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "dgebal_: n=0 info");
        ASSERT_EQ_INT(1, ilo, "dgebal_: n=0 ilo");
        ASSERT_EQ_INT(0, ihi, "dgebal_: n=0 ihi");
    }

    TEST_CASE("job=N sets ilo=1 ihi=n scale=1");
    {
        char job = 'N';
        int n = 3, lda = 3, ilo = -1, ihi = -1, info = -1;
        double a[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double scale[3] = {-1.0, -1.0, -1.0};
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "dgebal_: job=N info");
        ASSERT_EQ_INT(1, ilo, "dgebal_: job=N ilo");
        ASSERT_EQ_INT(3, ihi, "dgebal_: job=N ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "dgebal_: job=N scale[0]");
        ASSERT_EQ_DBL(1.0, scale[1], 1.0e-12, "dgebal_: job=N scale[1]");
        ASSERT_EQ_DBL(1.0, scale[2], 1.0e-12, "dgebal_: job=N scale[2]");
    }

    TEST_CASE("identity matrix stays balanced with job=S");
    {
        char job = 'S';
        int n = 3, lda = 3, ilo = -1, ihi = -1, info = -1;
        double a[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double scale[3] = {-1.0, -1.0, -1.0};
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "dgebal_: identity info");
        ASSERT_EQ_DBL(1.0, a[0], 1.0e-12, "dgebal_: identity A(0,0)");
        ASSERT_EQ_DBL(1.0, a[4], 1.0e-12, "dgebal_: identity A(1,1)");
        ASSERT_EQ_DBL(1.0, a[8], 1.0e-12, "dgebal_: identity A(2,2)");
    }

    TEST_CASE("imbalanced matrix gets scaled with job=S");
    {
        char job = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        double a[4] = {1.0, 0.001, 1000.0, 1.0};
        double scale[2] = {0.0, 0.0};
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "dgebal_: imbalanced info");
        /* Scale factors should be non-trivial for an imbalanced matrix */
        int any_nontrivial = (fabs(scale[0] - 1.0) > 1.0e-12) || (fabs(scale[1] - 1.0) > 1.0e-12);
        ASSERT_TRUE(any_nontrivial, "dgebal_: at least one scale != 1");
    }

    TEST_CASE("n=1 trivial case with job=B");
    {
        char job = 'B';
        int n = 1, lda = 1, ilo = -1, ihi = -1, info = -1;
        double a[1] = {42.0};
        double scale[1] = {-1.0};
        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "dgebal_: n=1 info");
        ASSERT_EQ_INT(1, ilo, "dgebal_: n=1 ilo");
        ASSERT_EQ_INT(1, ihi, "dgebal_: n=1 ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "dgebal_: n=1 scale");
        ASSERT_EQ_DBL(42.0, a[0], 1.0e-12, "dgebal_: n=1 diagonal preserved");
    }
}

int main(void) {
    srand(42);
    test_dgebal_basic();
    print_test_summary("dgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
