/* Tests for sgebak_ - single-precision backward balance transform */
#include "../test_common.h"
#include <math.h>

extern void sgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv,
                    int *info);
extern void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);

static void test_sgebak_basic(void) {
    TEST_SUITE("sgebak_ basic");

    TEST_CASE("n=0 quick return");
    {
        char job = 'S', side = 'R';
        int n = 0, ilo = 1, ihi = 0, m = 1, ldv = 1, info = -1;
        float scale[1] = {1.0F};
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, NULL, &ldv, &info);
        ASSERT_EQ_INT(0, info, "sgebak_: n=0 info");
    }

    TEST_CASE("job=N is a no-op");
    {
        char job = 'N', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        float scale[2] = {2.0F, 3.0F};
        float v[2] = {10.0F, 20.0F};
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "sgebak_: job=N info");
        ASSERT_EQ_FLT(10.0F, v[0], 1.0e-6F, "sgebak_: job=N v[0] unchanged");
        ASSERT_EQ_FLT(20.0F, v[1], 1.0e-6F, "sgebak_: job=N v[1] unchanged");
    }

    TEST_CASE("right side scales eigenvectors by scale factor");
    {
        char job = 'S', side = 'R';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        float scale[2] = {2.0F, 0.5F};
        float v[2] = {1.0F, 1.0F};
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "sgebak_: right info");
        ASSERT_EQ_FLT(2.0F, v[0], 1.0e-6F, "sgebak_: right v[0] = 1*2");
        ASSERT_EQ_FLT(0.5F, v[1], 1.0e-6F, "sgebak_: right v[1] = 1*0.5");
    }

    TEST_CASE("left side divides by scale factor");
    {
        char job = 'S', side = 'L';
        int n = 2, ilo = 1, ihi = 2, m = 1, ldv = 2, info = -1;
        float scale[2] = {2.0F, 0.5F};
        float v[2] = {4.0F, 1.0F};
        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "sgebak_: left info");
        ASSERT_EQ_FLT(2.0F, v[0], 1.0e-6F, "sgebak_: left v[0] = 4/2");
        ASSERT_EQ_FLT(2.0F, v[1], 1.0e-6F, "sgebak_: left v[1] = 1/0.5");
    }

    TEST_CASE("gebal then gebak round-trip preserves identity eigenvectors");
    {
        /* Balance a 2x2 matrix, then back-transform identity eigenvectors */
        char job_bal = 'S';
        int n = 2, lda = 2, ilo = -1, ihi = -1, info = -1;
        float a[4] = {1.0F, 0.01F, 100.0F, 1.0F};
        float scale[2] = {0.0F, 0.0F};
        sgebal_(&job_bal, &n, a, &lda, &ilo, &ihi, scale, &info);
        ASSERT_EQ_INT(0, info, "sgebak_: round-trip gebal info");

        /* Start with identity eigenvectors */
        char side = 'R';
        int m = 2, ldv = 2;
        float v[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        info = -1;
        sgebak_(&job_bal, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(0, info, "sgebak_: round-trip gebak info");
        /* After back-transform, v should be a diagonal scaling matrix */
        ASSERT_EQ_FLT(scale[0], v[0], 1.0e-6F, "sgebak_: round-trip v(0,0)=scale[0]");
        ASSERT_EQ_FLT(scale[1], v[3], 1.0e-6F, "sgebak_: round-trip v(1,1)=scale[1]");
    }
}

int main(void) {
    srand(42);
    test_sgebak_basic();
    print_test_summary("sgebak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
