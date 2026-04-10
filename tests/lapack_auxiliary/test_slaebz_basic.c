/* Test for slaebz_ */
#include "../test_common.h"

extern void slaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, float *abstol, float *reltol,
                    float *pivmin, float *d, float *e, float *e2, int *nval, float *ab, float *c, int *mout, int *nab,
                    float *work, int *iwork, int *info);

static int fb_ab_index(int interval, int endpoint, int leading_dimension) {
    return (endpoint * leading_dimension) + interval;
}

static void test_slaebz_invalid_ijob(void) {
    TEST_SUITE("slaebz_ basic");

    TEST_CASE("Rejects invalid ijob");
    {
        int ijob = 0;
        int nitmax = 0;
        int n = 1;
        int mmax = 1;
        int minp = 1;
        int nbmin = 0;
        float abstol = 0.0F;
        float reltol = 0.0F;
        float pivmin = 1.0e-6F;
        float d[1] = {1.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        int nval[1] = {0};
        float ab[2] = {0.0F, 2.0F};
        float c[1] = {1.0F};
        int mout = -1;
        int nab[2] = {0, 0};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        slaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "slaebz_ invalid ijob info");
    }
}

static void test_slaebz_initial_interval_counts(void) {
    TEST_CASE("Counts eigenvalues in initial intervals");
    {
        int ijob = 1;
        int nitmax = 0;
        int n = 2;
        int mmax = 3;
        int minp = 3;
        int nbmin = 0;
        float abstol = 0.0F;
        float reltol = 0.0F;
        float pivmin = 1.0e-6F;
        float d[2] = {1.0F, 3.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        int nval[3] = {0, 0, 0};
        float ab[6] = {-1.0F, 0.5F, 2.5F, 0.5F, 2.5F, 4.0F};
        float c[3] = {0.0F, 0.0F, 0.0F};
        int mout = -1;
        int nab[6] = {0, 0, 0, 0, 0, 0};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        int info = 0;

        slaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaebz_ interval count info");
        ASSERT_EQ_INT(mout, 2, "slaebz_ interval count total eigenvalues in union");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 0, mmax)], 0, "slaebz_ interval 0 lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 1, mmax)], 0, "slaebz_ interval 0 upper count");
        ASSERT_EQ_INT(nab[fb_ab_index(1, 0, mmax)], 0, "slaebz_ interval 1 lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(1, 1, mmax)], 1, "slaebz_ interval 1 upper count");
        ASSERT_EQ_INT(nab[fb_ab_index(2, 0, mmax)], 1, "slaebz_ interval 2 lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(2, 1, mmax)], 2, "slaebz_ interval 2 upper count");
    }
}

static void test_slaebz_refines_interval_queue(void) {
    TEST_CASE("Refines an interval into eigenvalue brackets");
    {
        int ijob = 1;
        int zero_iterations = 0;
        int nitmax = 24;
        int n = 2;
        int mmax = 4;
        int minp = 1;
        int nbmin = 0;
        float abstol = 1.0e-5F;
        float reltol = 0.0F;
        float pivmin = 1.0e-6F;
        float d[2] = {1.0F, 3.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        int nval[4] = {0, 0, 0, 0};
        float ab[8] = {0.0F, 0.0F, 0.0F, 0.0F, 4.0F, 0.0F, 0.0F, 0.0F};
        float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int mout = -1;
        int nab[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = 0;
        int found_first = 0;
        int found_second = 0;

        slaebz_(&ijob, &zero_iterations, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c,
                &mout, nab, work, iwork, &info);

        ijob = 2;
        slaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaebz_ refinement info");
        ASSERT_EQ_INT(mout, 2, "slaebz_ refinement interval count");

        for (int interval = 0; interval < mout; ++interval) {
            float lower = ab[fb_ab_index(interval, 0, mmax)];
            float upper = ab[fb_ab_index(interval, 1, mmax)];
            int lower_count = nab[fb_ab_index(interval, 0, mmax)];
            int upper_count = nab[fb_ab_index(interval, 1, mmax)];

            if (lower_count == 0 && upper_count == 1) {
                found_first = 1;
                ASSERT_TRUE(lower < 1.0F && 1.0F <= upper, "slaebz_ first eigenvalue bracket contains 1");
                ASSERT_TRUE((upper - lower) < 1.0e-4F, "slaebz_ first bracket converged");
            } else if (lower_count == 1 && upper_count == 2) {
                found_second = 1;
                ASSERT_TRUE(lower < 3.0F && 3.0F <= upper, "slaebz_ second eigenvalue bracket contains 3");
                ASSERT_TRUE((upper - lower) < 1.0e-4F, "slaebz_ second bracket converged");
            }
        }

        ASSERT_TRUE(found_first, "slaebz_ found bracket for first eigenvalue");
        ASSERT_TRUE(found_second, "slaebz_ found bracket for second eigenvalue");
    }
}

static void test_slaebz_inverts_sturm_count(void) {
    TEST_CASE("Inverts the Sturm count with ijob=3");
    {
        int ijob = 1;
        int zero_iterations = 0;
        int nitmax = 8;
        int n = 2;
        int mmax = 2;
        int minp = 1;
        int nbmin = 0;
        float abstol = 1.0e-5F;
        float reltol = 0.0F;
        float pivmin = 1.0e-6F;
        float d[2] = {1.0F, 3.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        int nval[2] = {1, 0};
        float ab[4] = {0.0F, 0.0F, 4.0F, 0.0F};
        float c[2] = {2.0F, 0.0F};
        int mout = -1;
        int nab[4] = {0, 0, 0, 0};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = 0;

        slaebz_(&ijob, &zero_iterations, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c,
                &mout, nab, work, iwork, &info);

        ijob = 3;
        slaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaebz_ inversion info");
        ASSERT_EQ_INT(mout, 1, "slaebz_ inversion interval count");
        ASSERT_EQ_FLT(ab[fb_ab_index(0, 0, mmax)], 2.0F, 0.0F, "slaebz_ inversion lower endpoint");
        ASSERT_EQ_FLT(ab[fb_ab_index(0, 1, mmax)], 2.0F, 0.0F, "slaebz_ inversion upper endpoint");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 0, mmax)], 1, "slaebz_ inversion lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 1, mmax)], 1, "slaebz_ inversion upper count");
    }
}

static void test_slaebz_reports_queue_overflow(void) {
    TEST_CASE("Reports queue overflow when mmax is too small");
    {
        int ijob = 1;
        int zero_iterations = 0;
        int nitmax = 1;
        int n = 2;
        int mmax = 1;
        int minp = 1;
        int nbmin = 0;
        float abstol = 1.0e-5F;
        float reltol = 0.0F;
        float pivmin = 1.0e-6F;
        float d[2] = {1.0F, 3.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        int nval[1] = {0};
        float ab[2] = {0.0F, 4.0F};
        float c[1] = {0.0F};
        int mout = -1;
        int nab[2] = {0, 0};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        slaebz_(&ijob, &zero_iterations, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c,
                &mout, nab, work, iwork, &info);

        ijob = 2;
        slaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 2, "slaebz_ queue overflow info");
    }
}

int main(void) {
    srand(42);
    test_slaebz_invalid_ijob();
    test_slaebz_initial_interval_counts();
    test_slaebz_refines_interval_queue();
    test_slaebz_inverts_sturm_count();
    test_slaebz_reports_queue_overflow();
    print_test_summary("slaebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
