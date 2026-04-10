/* Test for dlaebz_ */
#include "../test_common.h"

extern void dlaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, double *abstol, double *reltol,
                    double *pivmin, double *d, double *e, double *e2, int *nval, double *ab, double *c, int *mout,
                    int *nab, double *work, int *iwork, int *info);

static int fb_ab_index(int interval, int endpoint, int leading_dimension) {
    return (endpoint * leading_dimension) + interval;
}

static void test_dlaebz_invalid_ijob(void) {
    TEST_SUITE("dlaebz_ basic");

    TEST_CASE("Rejects invalid ijob");
    {
        int ijob = 0;
        int nitmax = 0;
        int n = 1;
        int mmax = 1;
        int minp = 1;
        int nbmin = 0;
        double abstol = 0.0;
        double reltol = 0.0;
        double pivmin = 1.0e-12;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        int nval[1] = {0};
        double ab[2] = {0.0, 2.0};
        double c[1] = {1.0};
        int mout = -1;
        int nab[2] = {0, 0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dlaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "dlaebz_ invalid ijob info");
    }
}

static void test_dlaebz_initial_interval_counts(void) {
    TEST_CASE("Counts eigenvalues in initial intervals");
    {
        int ijob = 1;
        int nitmax = 0;
        int n = 2;
        int mmax = 3;
        int minp = 3;
        int nbmin = 0;
        double abstol = 0.0;
        double reltol = 0.0;
        double pivmin = 1.0e-12;
        double d[2] = {1.0, 3.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        int nval[3] = {0, 0, 0};
        double ab[6] = {-1.0, 0.5, 2.5, 0.5, 2.5, 4.0};
        double c[3] = {0.0, 0.0, 0.0};
        int mout = -1;
        int nab[6] = {0, 0, 0, 0, 0, 0};
        double work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        int info = 0;

        dlaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaebz_ interval count info");
        ASSERT_EQ_INT(mout, 2, "dlaebz_ interval count total eigenvalues in union");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 0, mmax)], 0, "dlaebz_ interval 0 lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 1, mmax)], 0, "dlaebz_ interval 0 upper count");
        ASSERT_EQ_INT(nab[fb_ab_index(1, 0, mmax)], 0, "dlaebz_ interval 1 lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(1, 1, mmax)], 1, "dlaebz_ interval 1 upper count");
        ASSERT_EQ_INT(nab[fb_ab_index(2, 0, mmax)], 1, "dlaebz_ interval 2 lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(2, 1, mmax)], 2, "dlaebz_ interval 2 upper count");
    }
}

static void test_dlaebz_refines_interval_queue(void) {
    TEST_CASE("Refines an interval into eigenvalue brackets");
    {
        int ijob = 1;
        int zero_iterations = 0;
        int nitmax = 64;
        int n = 2;
        int mmax = 4;
        int minp = 1;
        int nbmin = 0;
        double abstol = 1.0e-12;
        double reltol = 0.0;
        double pivmin = 1.0e-12;
        double d[2] = {1.0, 3.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        int nval[4] = {0, 0, 0, 0};
        double ab[8] = {0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0};
        double c[4] = {0.0, 0.0, 0.0, 0.0};
        int mout = -1;
        int nab[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = 0;
        int found_first = 0;
        int found_second = 0;

        dlaebz_(&ijob, &zero_iterations, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c,
                &mout, nab, work, iwork, &info);

        ijob = 2;
        dlaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaebz_ refinement info");
        ASSERT_EQ_INT(mout, 2, "dlaebz_ refinement interval count");

        for (int interval = 0; interval < mout; ++interval) {
            double lower = ab[fb_ab_index(interval, 0, mmax)];
            double upper = ab[fb_ab_index(interval, 1, mmax)];
            int lower_count = nab[fb_ab_index(interval, 0, mmax)];
            int upper_count = nab[fb_ab_index(interval, 1, mmax)];

            if (lower_count == 0 && upper_count == 1) {
                found_first = 1;
                ASSERT_TRUE(lower < 1.0 && upper >= (1.0 - pivmin),
                            "dlaebz_ first eigenvalue bracket reaches 1 within pivmin");
                ASSERT_TRUE((upper - lower) < 1.0e-6, "dlaebz_ first bracket converged");
            } else if (lower_count == 1 && upper_count == 2) {
                found_second = 1;
                ASSERT_TRUE(lower < 3.0 && upper >= (3.0 - pivmin),
                            "dlaebz_ second eigenvalue bracket reaches 3 within pivmin");
                ASSERT_TRUE((upper - lower) < 1.0e-6, "dlaebz_ second bracket converged");
            }
        }

        ASSERT_TRUE(found_first, "dlaebz_ found bracket for first eigenvalue");
        ASSERT_TRUE(found_second, "dlaebz_ found bracket for second eigenvalue");
    }
}

static void test_dlaebz_inverts_sturm_count(void) {
    TEST_CASE("Inverts the Sturm count with ijob=3");
    {
        int ijob = 1;
        int zero_iterations = 0;
        int nitmax = 8;
        int n = 2;
        int mmax = 2;
        int minp = 1;
        int nbmin = 0;
        double abstol = 1.0e-12;
        double reltol = 0.0;
        double pivmin = 1.0e-12;
        double d[2] = {1.0, 3.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        int nval[2] = {1, 0};
        double ab[4] = {0.0, 0.0, 4.0, 0.0};
        double c[2] = {2.0, 0.0};
        int mout = -1;
        int nab[4] = {0, 0, 0, 0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = 0;

        dlaebz_(&ijob, &zero_iterations, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c,
                &mout, nab, work, iwork, &info);

        ijob = 3;
        dlaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaebz_ inversion info");
        ASSERT_EQ_INT(mout, 1, "dlaebz_ inversion interval count");
        ASSERT_EQ_DBL(ab[fb_ab_index(0, 0, mmax)], 2.0, 0.0, "dlaebz_ inversion lower endpoint");
        ASSERT_EQ_DBL(ab[fb_ab_index(0, 1, mmax)], 2.0, 0.0, "dlaebz_ inversion upper endpoint");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 0, mmax)], 1, "dlaebz_ inversion lower count");
        ASSERT_EQ_INT(nab[fb_ab_index(0, 1, mmax)], 1, "dlaebz_ inversion upper count");
    }
}

static void test_dlaebz_reports_queue_overflow(void) {
    TEST_CASE("Reports queue overflow when mmax is too small");
    {
        int ijob = 1;
        int zero_iterations = 0;
        int nitmax = 1;
        int n = 2;
        int mmax = 1;
        int minp = 1;
        int nbmin = 0;
        double abstol = 1.0e-12;
        double reltol = 0.0;
        double pivmin = 1.0e-12;
        double d[2] = {1.0, 3.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        int nval[1] = {0};
        double ab[2] = {0.0, 4.0};
        double c[1] = {0.0};
        int mout = -1;
        int nab[2] = {0, 0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dlaebz_(&ijob, &zero_iterations, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c,
                &mout, nab, work, iwork, &info);

        ijob = 2;
        dlaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 2, "dlaebz_ queue overflow info");
    }
}

int main(void) {
    srand(42);
    test_dlaebz_invalid_ijob();
    test_dlaebz_initial_interval_counts();
    test_dlaebz_refines_interval_queue();
    test_dlaebz_inverts_sturm_count();
    test_dlaebz_reports_queue_overflow();
    print_test_summary("dlaebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
