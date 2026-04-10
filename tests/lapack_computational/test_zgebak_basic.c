/* Tests for zgebak_ - complex double-precision backward balance transform */
#include "../test_common.h"
#include <math.h>

extern void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v,
                    int *ldv, int *info);

static void test_zgebak_basic(void) {
    TEST_SUITE("zgebak_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'S', side = 'R';
        int n = 0, ilo = 1, ihi = 0, m = 1, ldv = 1, info = -1;
        double scale[1] = {1.0};
        zgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, NULL, &ldv, &info);
        ASSERT_EQ_INT(0, info, "zgebak_: n=0 info");
    }

    TEST_CASE("job=N is a no-op");
    {
        char job = 'N', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        double scale[2] = {2.0, 3.0};
        double _Complex v[2] = {(10.0 + 1.0 * _Complex_I), (20.0 + 2.0 * _Complex_I)};
        zgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "zgebak_: job=N info");
        ASSERT_EQ_DBL(10.0, __real__ v[0], 1.0e-12, "zgebak_: job=N v[0] real unchanged");
        ASSERT_EQ_DBL(1.0, __imag__ v[0], 1.0e-12, "zgebak_: job=N v[0] imag unchanged");
        ASSERT_EQ_DBL(20.0, __real__ v[1], 1.0e-12, "zgebak_: job=N v[1] real unchanged");
        ASSERT_EQ_DBL(2.0, __imag__ v[1], 1.0e-12, "zgebak_: job=N v[1] imag unchanged");
    }

    TEST_CASE("right side scales complex eigenvectors");
    {
        char job = 'S', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        double scale[2] = {2.0, 0.5};
        double _Complex v[2] = {(1.0 + 1.0 * _Complex_I), (1.0 + 1.0 * _Complex_I)};
        zgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "zgebak_: right info");
        ASSERT_EQ_DBL(2.0, __real__ v[0], 1.0e-12, "zgebak_: right v[0] real = 1*2");
        ASSERT_EQ_DBL(2.0, __imag__ v[0], 1.0e-12, "zgebak_: right v[0] imag = 1*2");
        ASSERT_EQ_DBL(0.5, __real__ v[1], 1.0e-12, "zgebak_: right v[1] real = 1*0.5");
        ASSERT_EQ_DBL(0.5, __imag__ v[1], 1.0e-12, "zgebak_: right v[1] imag = 1*0.5");
    }

    TEST_CASE("left side divides complex eigenvectors");
    {
        char job = 'S', side = 'L';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        double scale[2] = {2.0, 0.5};
        double _Complex v[2] = {(4.0 + 2.0 * _Complex_I), (1.0 + 0.5 * _Complex_I)};
        zgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "zgebak_: left info");
        ASSERT_EQ_DBL(2.0, __real__ v[0], 1.0e-12, "zgebak_: left v[0] real = 4/2");
        ASSERT_EQ_DBL(1.0, __imag__ v[0], 1.0e-12, "zgebak_: left v[0] imag = 2/2");
        ASSERT_EQ_DBL(2.0, __real__ v[1], 1.0e-12, "zgebak_: left v[1] real = 1/0.5");
        ASSERT_EQ_DBL(1.0, __imag__ v[1], 1.0e-12, "zgebak_: left v[1] imag = 0.5/0.5");
    }

    TEST_CASE("m=0 quick return");
    {
        char job = 'S', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 0, ldv = 2, info = -1;
        double scale[2] = {2.0, 3.0};
        double _Complex v[2] = {(1.0 + 0.0 * _Complex_I), (1.0 + 0.0 * _Complex_I)};
        zgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "zgebak_: m=0 info");
        ASSERT_EQ_DBL(1.0, __real__ v[0], 1.0e-12, "zgebak_: m=0 v[0] unchanged");
    }
}

int main(void) {
    srand(42);
    test_zgebak_basic();
    print_test_summary("zgebak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
