/* Tests for dgebak_ - double-precision backward balance transform */
#include "../test_common.h"
#include <math.h>

extern void dgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv,
                    int *info);
extern void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);

static void test_dgebak_basic(void) {
    TEST_SUITE("dgebak_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'S', side = 'R';
        int n = 0, ilo = 1, ihi = 0, m = 1, ldv = 1, info = -1;
        double scale[1] = {1.0};
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, NULL, &ldv, &info);
        ASSERT_EQ_INT(0, info, "dgebak_: n=0 info");
    }

    TEST_CASE("job=N is a no-op");
    {
        char job = 'N', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        double scale[2] = {2.0, 3.0};
        double v[2] = {10.0, 20.0};
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "dgebak_: job=N info");
        ASSERT_EQ_DBL(10.0, v[0], 1.0e-12, "dgebak_: job=N v[0] unchanged");
        ASSERT_EQ_DBL(20.0, v[1], 1.0e-12, "dgebak_: job=N v[1] unchanged");
    }

    TEST_CASE("right side scales eigenvectors by scale factor");
    {
        char job = 'S', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        double scale[2] = {2.0, 0.5};
        double v[2] = {1.0, 1.0};
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "dgebak_: right info");
        ASSERT_EQ_DBL(2.0, v[0], 1.0e-12, "dgebak_: right v[0] = 1*2");
        ASSERT_EQ_DBL(0.5, v[1], 1.0e-12, "dgebak_: right v[1] = 1*0.5");
    }

    TEST_CASE("left side divides by scale factor");
    {
        char job = 'S', side = 'L';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        double scale[2] = {2.0, 0.5};
        double v[2] = {4.0, 1.0};
        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "dgebak_: left info");
        ASSERT_EQ_DBL(2.0, v[0], 1.0e-12, "dgebak_: left v[0] = 4/2");
        ASSERT_EQ_DBL(2.0, v[1], 1.0e-12, "dgebak_: left v[1] = 1/0.5");
    }

    TEST_CASE("gebal then gebak round-trip preserves identity eigenvectors");
    {
        char job_bal = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        double a[4] = {1.0, 0.01, 100.0, 1.0};
        double scale[2] = {0.0, 0.0};
        dgebal_(&job_bal, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "dgebak_: round-trip gebal info");

        char side = 'R';
        int m = 2, ldv = 2;
        double v[4] = {1.0, 0.0, 0.0, 1.0};
        info = -1;
        dgebak_(&job_bal, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "dgebak_: round-trip gebak info");
        ASSERT_EQ_DBL(scale[0], v[0], 1.0e-12, "dgebak_: round-trip v(0,0)=scale[0]");
        ASSERT_EQ_DBL(scale[1], v[3], 1.0e-12, "dgebak_: round-trip v(1,1)=scale[1]");
    }
}

int main(void) {
    srand(42);
    test_dgebak_basic();
    print_test_summary("dgebak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
