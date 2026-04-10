/* Tests for cgebak_ - complex single-precision backward balance transform */
#include "../test_common.h"
#include <math.h>

extern void cgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v,
                    int *ldv, int *info);

static void test_cgebak_basic(void) {
    TEST_SUITE("cgebak_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'S', side = 'R';
        int n = 0, ilo = 1, ihi = 0, m = 1, ldv = 1, info = -1;
        float scale[1] = {1.0F};
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, NULL, &ldv, &info);
        ASSERT_EQ_INT(0, info, "cgebak_: n=0 info");
    }

    TEST_CASE("job=N is a no-op");
    {
        char job = 'N', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        float scale[2] = {2.0F, 3.0F};
        float _Complex v[2] = {(10.0F + 1.0F * _Complex_I), (20.0F + 2.0F * _Complex_I)};
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "cgebak_: job=N info");
        ASSERT_EQ_FLT(10.0F, __real__ v[0], 1.0e-6F, "cgebak_: job=N v[0] real unchanged");
        ASSERT_EQ_FLT(1.0F, __imag__ v[0], 1.0e-6F, "cgebak_: job=N v[0] imag unchanged");
        ASSERT_EQ_FLT(20.0F, __real__ v[1], 1.0e-6F, "cgebak_: job=N v[1] real unchanged");
        ASSERT_EQ_FLT(2.0F, __imag__ v[1], 1.0e-6F, "cgebak_: job=N v[1] imag unchanged");
    }

    TEST_CASE("right side scales complex eigenvectors");
    {
        char job = 'S', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        float scale[2] = {2.0F, 0.5F};
        float _Complex v[2] = {(1.0F + 1.0F * _Complex_I), (1.0F + 1.0F * _Complex_I)};
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "cgebak_: right info");
        ASSERT_EQ_FLT(2.0F, __real__ v[0], 1.0e-6F, "cgebak_: right v[0] real = 1*2");
        ASSERT_EQ_FLT(2.0F, __imag__ v[0], 1.0e-6F, "cgebak_: right v[0] imag = 1*2");
        ASSERT_EQ_FLT(0.5F, __real__ v[1], 1.0e-6F, "cgebak_: right v[1] real = 1*0.5");
        ASSERT_EQ_FLT(0.5F, __imag__ v[1], 1.0e-6F, "cgebak_: right v[1] imag = 1*0.5");
    }

    TEST_CASE("left side divides complex eigenvectors");
    {
        char job = 'S', side = 'L';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        float scale[2] = {2.0F, 0.5F};
        float _Complex v[2] = {(4.0F + 2.0F * _Complex_I), (1.0F + 0.5F * _Complex_I)};
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "cgebak_: left info");
        ASSERT_EQ_FLT(2.0F, __real__ v[0], 1.0e-6F, "cgebak_: left v[0] real = 4/2");
        ASSERT_EQ_FLT(1.0F, __imag__ v[0], 1.0e-6F, "cgebak_: left v[0] imag = 2/2");
        ASSERT_EQ_FLT(2.0F, __real__ v[1], 1.0e-6F, "cgebak_: left v[1] real = 1/0.5");
        ASSERT_EQ_FLT(1.0F, __imag__ v[1], 1.0e-6F, "cgebak_: left v[1] imag = 0.5/0.5");
    }

    TEST_CASE("m=0 quick return");
    {
        char job = 'S', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 0, ldv = 2, info = -1;
        float scale[2] = {2.0F, 3.0F};
        float _Complex v[2] = {(1.0F + 0.0F * _Complex_I), (1.0F + 0.0F * _Complex_I)};
        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "cgebak_: m=0 info");
        /* v should be unchanged */
        ASSERT_EQ_FLT(1.0F, __real__ v[0], 1.0e-6F, "cgebak_: m=0 v[0] unchanged");
    }
}

int main(void) {
    srand(42);
    test_cgebak_basic();
    print_test_summary("cgebak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
