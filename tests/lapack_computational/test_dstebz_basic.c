/* Tests for dstebz_ */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void dstebz_(const char *range, const char *order, const int *n, const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);

static void assert_spectrum_double(const double *actual, const double *expected, int count, double tol,
                                   const char *label) {
    char message[128];

    for (int i = 0; i < count; i++) {
        snprintf(message, sizeof(message), "%s eigenvalue %d", label, i);
        ASSERT_EQ_DBL(actual[i], expected[i], tol, message);
    }
}

static void assert_int_values(const int *actual, const int *expected, int count, const char *label) {
    char message[128];

    for (int i = 0; i < count; i++) {
        snprintf(message, sizeof(message), "%s value %d", label, i);
        ASSERT_EQ_INT(actual[i], expected[i], message);
    }
}

static void test_dstebz_basic(void) {
    TEST_SUITE("dstebz_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        const char range = 'A';
        const char order = 'E';
        const int n = -1;
        const double vl = 0.0;
        const double vu = 0.0;
        const int il = 1;
        const int iu = 1;
        const double abstol = 0.0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        int m = 7;
        int nsplit = 7;
        double w[1] = {0.0};
        int iblock[1] = {0};
        int isplit[1] = {0};
        double work[4] = {0.0};
        int iwork[4] = {0};
        int info = 0;

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, -3, "dstebz_ rejects negative n");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        const char range = 'N';
        const char order = 'E';
        const int n = 1;
        const double vl = 0.0;
        const double vu = 0.0;
        const int il = 1;
        const int iu = 1;
        const double abstol = 0.0;
        double d[1] = {2.0};
        double e[1] = {0.0};
        int m = 0;
        int nsplit = 0;
        double w[1] = {0.0};
        int iblock[1] = {0};
        int isplit[1] = {0};
        double work[4] = {0.0};
        int iwork[4] = {0};
        int info = 0;

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, -1, "dstebz_ rejects invalid range");
    }

    TEST_CASE("n=0 quick return leaves empty result");
    {
        const char range = 'A';
        const char order = 'E';
        const int n = 0;
        const double vl = 0.0;
        const double vu = 0.0;
        const int il = 1;
        const int iu = 1;
        const double abstol = 0.0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        int m = 3;
        int nsplit = 4;
        double w[1] = {0.0};
        int iblock[1] = {0};
        int isplit[1] = {0};
        double work[4] = {0.0};
        int iwork[4] = {0};
        int info = 0;

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dstebz_ n=0 info");
        ASSERT_EQ_INT(m, 0, "dstebz_ n=0 eigenvalue count");
        ASSERT_EQ_INT(nsplit, 0, "dstebz_ n=0 split count");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        const char range = 'A';
        const char order = 'E';
        const int n = 2;
        const double vl = 0.0;
        const double vu = 0.0;
        const int il = 1;
        const int iu = 2;
        const double abstol = 0.0;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        int m = 0;
        int nsplit = 0;
        double w[2] = {0.0, 0.0};
        int iblock[2] = {0, 0};
        int isplit[2] = {0, 0};
        double work[8] = {0.0};
        int iwork[8] = {0};
        int info = 0;
        const double root5 = sqrt(5.0);
        const double expected[2] = {0.5 * (5.0 - root5), 0.5 * (5.0 + root5)};
        const int expected_blocks[2] = {1, 1};

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dstebz_ full range info");
        ASSERT_EQ_INT(m, 2, "dstebz_ full range count");
        ASSERT_EQ_INT(nsplit, 1, "dstebz_ full range split count");
        ASSERT_EQ_INT(isplit[0], 2, "dstebz_ full range split index");
        assert_spectrum_double(w, expected, 2, 1.0E-12, "dstebz_ full range");
        assert_int_values(iblock, expected_blocks, 2, "dstebz_ full range block");
    }

    TEST_CASE("Interval selection returns only eigenvalues inside (vl, vu]");
    {
        const char range = 'V';
        const char order = 'E';
        const int n = 3;
        const double vl = 1.0;
        const double vu = 3.0;
        const int il = 1;
        const int iu = 3;
        const double abstol = 0.0;
        double d[3] = {2.0, 2.0, 2.0};
        double e[2] = {1.0, 1.0};
        int m = 0;
        int nsplit = 0;
        double w[3] = {0.0, 0.0, 0.0};
        int iblock[3] = {0, 0, 0};
        int isplit[3] = {0, 0, 0};
        double work[12] = {0.0};
        int iwork[12] = {0};
        int info = 0;

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dstebz_ interval info");
        ASSERT_EQ_INT(m, 1, "dstebz_ interval count");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "dstebz_ interval eigenvalue");
        ASSERT_EQ_INT(iblock[0], 1, "dstebz_ interval block");
    }

    TEST_CASE("Index selection returns the requested global slice");
    {
        const char range = 'I';
        const char order = 'E';
        const int n = 4;
        const double vl = 0.0;
        const double vu = 0.0;
        const int il = 2;
        const int iu = 3;
        const double abstol = 0.0;
        double d[4] = {4.0, 1.0, 3.0, 2.0};
        double e[3] = {0.0, 0.0, 0.0};
        int m = 0;
        int nsplit = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int isplit[4] = {0, 0, 0, 0};
        double work[16] = {0.0};
        int iwork[16] = {0};
        int info = 0;
        const double expected[2] = {2.0, 3.0};
        const int expected_splits[4] = {1, 2, 3, 4};

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dstebz_ index info");
        ASSERT_EQ_INT(m, 2, "dstebz_ index count");
        ASSERT_EQ_INT(nsplit, 4, "dstebz_ index split count");
        assert_spectrum_double(w, expected, 2, 1.0E-12, "dstebz_ index");
        assert_int_values(isplit, expected_splits, 4, "dstebz_ index split");
    }

    TEST_CASE("Block ordering groups split blocks before sorting globally");
    {
        const char range = 'A';
        const char order = 'B';
        const int n = 4;
        const double vl = 0.0;
        const double vu = 0.0;
        const int il = 1;
        const int iu = 4;
        const double abstol = 0.0;
        double d[4] = {2.0, 1.0, 10.0, 20.0};
        double e[3] = {1.0, 0.0, 0.0};
        int m = 0;
        int nsplit = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int isplit[4] = {0, 0, 0, 0};
        double work[16] = {0.0};
        int iwork[16] = {0};
        int info = 0;
        const double root5 = sqrt(5.0);
        const double expected[4] = {0.5 * (3.0 - root5), 0.5 * (3.0 + root5), 10.0, 20.0};
        const int expected_blocks[4] = {1, 1, 2, 3};
        const int expected_splits[3] = {2, 3, 4};

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dstebz_ block order info");
        ASSERT_EQ_INT(m, 4, "dstebz_ block order count");
        ASSERT_EQ_INT(nsplit, 3, "dstebz_ block order split count");
        assert_spectrum_double(w, expected, 4, 1.0E-12, "dstebz_ block order");
        assert_int_values(iblock, expected_blocks, 4, "dstebz_ block ids");
        assert_int_values(isplit, expected_splits, 3, "dstebz_ block splits");
    }
}

int main(void) {
    srand(42);
    test_dstebz_basic();
    print_test_summary("dstebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
