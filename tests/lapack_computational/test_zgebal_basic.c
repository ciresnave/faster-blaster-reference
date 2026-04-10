/* Tests for zgebal_ - complex double-precision matrix balancing */
#include "../test_common.h"
#include <math.h>

extern void zgebal_(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);

static void test_zgebal_basic(void) {
    TEST_SUITE("zgebal_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'B';
        int n = 0, lda = 1, ilo = -1, ihi = -1, info = -1;
        double scale[1] = {-1.0};
        zgebal_(&job, &n, NULL, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "zgebal_: n=0 info");
        ASSERT_EQ_INT(1, ilo, "zgebal_: n=0 ilo");
        ASSERT_EQ_INT(0, ihi, "zgebal_: n=0 ihi");
    }

    TEST_CASE("job=N sets ilo=1 ihi=n scale=1");
    {
        char job = 'N';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        double _Complex a[4] = {(1.0 + 0.0 * _Complex_I), (2.0 + 0.0 * _Complex_I), (3.0 + 0.0 * _Complex_I),
                                (4.0 + 0.0 * _Complex_I)};
        double scale[2] = {-1.0, -1.0};
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "zgebal_: job=N info");
        ASSERT_EQ_INT(1, ilo, "zgebal_: job=N ilo");
        ASSERT_EQ_INT(2, ihi, "zgebal_: job=N ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "zgebal_: job=N scale[0]");
        ASSERT_EQ_DBL(1.0, scale[1], 1.0e-12, "zgebal_: job=N scale[1]");
    }

    TEST_CASE("complex identity stays balanced with job=S");
    {
        char job = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        double _Complex a[4] = {(1.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I),
                                (1.0 + 0.0 * _Complex_I)};
        double scale[2] = {-1.0, -1.0};
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "zgebal_: identity info");
        ASSERT_EQ_DBL(1.0, __real__ a[0], 1.0e-12, "zgebal_: identity A(0,0) real");
        ASSERT_EQ_DBL(1.0, __real__ a[3], 1.0e-12, "zgebal_: identity A(1,1) real");
    }

    TEST_CASE("imbalanced complex matrix gets scaled with job=S");
    {
        char job = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        double _Complex a[4] = {(1.0 + 0.0 * _Complex_I), (0.0 + 0.001 * _Complex_I), (0.0 + 1000.0 * _Complex_I),
                                (1.0 + 0.0 * _Complex_I)};
        double scale[2] = {0.0, 0.0};
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "zgebal_: imbalanced info");
        /* Scale factors should be non-trivial for an imbalanced matrix */
        int any_nontrivial = (fabs(scale[0] - 1.0) > 1.0e-12) || (fabs(scale[1] - 1.0) > 1.0e-12);
        ASSERT_TRUE(any_nontrivial, "zgebal_: at least one scale != 1");
    }

    TEST_CASE("n=1 trivial case with job=B");
    {
        char job = 'B';
        int n = 1, lda = 1, ilo = -1, ihi = -1, info = -1;
        double _Complex a[1] = {(42.0 + 7.0 * _Complex_I)};
        double scale[1] = {-1.0};
        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "zgebal_: n=1 info");
        ASSERT_EQ_INT(1, ilo, "zgebal_: n=1 ilo");
        ASSERT_EQ_INT(1, ihi, "zgebal_: n=1 ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "zgebal_: n=1 scale");
    }
}

int main(void) {
    srand(42);
    test_zgebal_basic();
    print_test_summary("zgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
