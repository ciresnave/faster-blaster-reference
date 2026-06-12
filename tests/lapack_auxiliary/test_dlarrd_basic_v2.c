/* Additional focused tests for dlarrd_ */
#include "../test_common.h"
#include <math.h>

extern void dlarrd_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                    const int *il, const int *iu, double *gers, const double *reltol, const double *d, const double *e,
                    const double *e2, const double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr,
                    double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);

static double dlarrd_block1_small(void) {
    return 0.5 * (11.0 - sqrt(13.0));
}

static double dlarrd_block1_large(void) {
    return 0.5 * (11.0 + sqrt(13.0));
}

static double dlarrd_block2_small(void) {
    return 0.5 * (3.0 - sqrt(2.0));
}

static double dlarrd_block2_large(void) {
    return 0.5 * (3.0 + sqrt(2.0));
}

static void assert_double_tail_preserved(const double *values, int start, int end, double expected, const char *label) {
    for (int index = start; index < end; ++index) {
        ASSERT_EQ_DBL(expected, values[index], 0.0, label);
    }
}

static void assert_int_tail_preserved(const int *values, int start, int end, int expected, const char *label) {
    for (int index = start; index < end; ++index) {
        ASSERT_EQ_INT(expected, values[index], label);
    }
}

static void fill_double_buffer(double *values, int count, double value) {
    for (int index = 0; index < count; ++index) {
        values[index] = value;
    }
}

static void fill_int_buffer(int *values, int count, int value) {
    for (int index = 0; index < count; ++index) {
        values[index] = value;
    }
}

static void fill_split_matrix(double *d, double *e, double *e2) {
    d[0] = 4.0;
    d[1] = 7.0;
    d[2] = 1.0;
    d[3] = 2.0;
    e[0] = 1.0;
    e[1] = 0.0;
    e[2] = 0.5;
    e[3] = 0.0;
    e2[0] = 1.0;
    e2[1] = 0.0;
    e2[2] = 0.25;
    e2[3] = 0.0;
}

static void test_dlarrd_basic_v2(void) {
    TEST_SUITE("dlarrd_ basic v2");

    TEST_CASE("Non-unit padded workspace layout returns interval subset in eigenvalue order");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        double vl = 1.0;
        double vu = 5.0;
        int il = 0;
        int iu = 0;
        double gers[12];
        double reltol = 1.0e-12;
        double d[6] = {31.0, 31.0, 31.0, 31.0, 31.0, 31.0};
        double e[6] = {-41.0, -41.0, -41.0, -41.0, -41.0, -41.0};
        double e2[6] = {61.0, 61.0, 61.0, 61.0, 61.0, 61.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        double w[6];
        double werr[6];
        double wl = 0.0;
        double wu = 0.0;
        int iblock[6];
        int indexw[6];
        double work[20];
        int iwork[16];
        int info = -1;

        fill_split_matrix(d, e, e2);
        fill_double_buffer(gers, 12, 101.0);
        fill_int_buffer(isplit, 6, -77);
        fill_double_buffer(w, 6, 71.0);
        fill_double_buffer(werr, 6, 81.0);
        fill_int_buffer(iblock, 6, -87);
        fill_int_buffer(indexw, 6, -97);
        fill_double_buffer(work, 20, 111.0);
        fill_int_buffer(iwork, 16, -107);

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd padded interval info");
        ASSERT_EQ_INT(2, nsplit, "dlarrd padded interval nsplit");
        ASSERT_EQ_INT(2, isplit[0], "dlarrd padded interval split 1");
        ASSERT_EQ_INT(4, isplit[1], "dlarrd padded interval split 2");
        ASSERT_EQ_INT(2, m, "dlarrd padded interval count");
        ASSERT_EQ_DBL(dlarrd_block2_large(), w[0], 1.0e-10, "dlarrd padded interval first eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block1_small(), w[1], 1.0e-10, "dlarrd padded interval second eigenvalue");
        ASSERT_EQ_INT(2, iblock[0], "dlarrd padded interval first block");
        ASSERT_EQ_INT(1, iblock[1], "dlarrd padded interval second block");
        ASSERT_EQ_INT(2, indexw[0], "dlarrd padded interval first index");
        ASSERT_EQ_INT(1, indexw[1], "dlarrd padded interval second index");
        ASSERT_EQ_DBL(vl, wl, 0.0, "dlarrd padded interval wl");
        ASSERT_EQ_DBL(vu, wu, 0.0, "dlarrd padded interval wu");
        ASSERT_TRUE(werr[0] >= pivmin && werr[1] >= pivmin, "dlarrd padded interval error bounds populated");
        assert_double_tail_preserved(d, 4, 6, 31.0, "dlarrd padded interval d tail");
        assert_double_tail_preserved(e, 4, 6, -41.0, "dlarrd padded interval e tail");
        assert_double_tail_preserved(e2, 4, 6, 61.0, "dlarrd padded interval e2 tail");
        assert_double_tail_preserved(gers, 8, 12, 101.0, "dlarrd padded interval gers tail");
        assert_int_tail_preserved(isplit, 4, 6, -77, "dlarrd padded interval isplit tail");
        assert_double_tail_preserved(w, 4, 6, 71.0, "dlarrd padded interval w tail");
        assert_double_tail_preserved(werr, 4, 6, 81.0, "dlarrd padded interval werr tail");
        assert_int_tail_preserved(iblock, 4, 6, -87, "dlarrd padded interval iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -97, "dlarrd padded interval indexw tail");
        assert_double_tail_preserved(work, 16, 20, 111.0, "dlarrd padded interval work tail");
        assert_int_tail_preserved(iwork, 12, 16, -107, "dlarrd padded interval iwork tail");
    }

    TEST_CASE("Non-unit padded workspace layout returns indexed subset in block order");
    {
        char range = 'I';
        char order = 'B';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double gers[12];
        double reltol = 1.0e-12;
        double d[6] = {37.0, 37.0, 37.0, 37.0, 37.0, 37.0};
        double e[6] = {-47.0, -47.0, -47.0, -47.0, -47.0, -47.0};
        double e2[6] = {67.0, 67.0, 67.0, 67.0, 67.0, 67.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        double w[6];
        double werr[6];
        double wl = 0.0;
        double wu = 0.0;
        int iblock[6];
        int indexw[6];
        double work[20];
        int iwork[16];
        int info = -1;

        fill_split_matrix(d, e, e2);
        fill_double_buffer(gers, 12, 201.0);
        fill_int_buffer(isplit, 6, -177);
        fill_double_buffer(w, 6, 171.0);
        fill_double_buffer(werr, 6, 181.0);
        fill_int_buffer(iblock, 6, -187);
        fill_int_buffer(indexw, 6, -197);
        fill_double_buffer(work, 20, 211.0);
        fill_int_buffer(iwork, 16, -207);

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd padded index info");
        ASSERT_EQ_INT(2, m, "dlarrd padded index count");
        ASSERT_EQ_DBL(dlarrd_block1_small(), w[0], 1.0e-10, "dlarrd padded index first eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block2_large(), w[1], 1.0e-10, "dlarrd padded index second eigenvalue");
        ASSERT_EQ_INT(1, iblock[0], "dlarrd padded index first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarrd padded index second block");
        ASSERT_EQ_INT(1, indexw[0], "dlarrd padded index first local index");
        ASSERT_EQ_INT(2, indexw[1], "dlarrd padded index second local index");
        ASSERT_TRUE(wl < dlarrd_block2_large(), "dlarrd padded index lower bound brackets selection");
        ASSERT_TRUE(wu > dlarrd_block1_small(), "dlarrd padded index upper bound brackets selection");
        assert_double_tail_preserved(d, 4, 6, 37.0, "dlarrd padded index d tail");
        assert_double_tail_preserved(e, 4, 6, -47.0, "dlarrd padded index e tail");
        assert_double_tail_preserved(e2, 4, 6, 67.0, "dlarrd padded index e2 tail");
        assert_double_tail_preserved(gers, 8, 12, 201.0, "dlarrd padded index gers tail");
        assert_int_tail_preserved(isplit, 4, 6, -177, "dlarrd padded index isplit tail");
        assert_double_tail_preserved(w, 4, 6, 171.0, "dlarrd padded index w tail");
        assert_double_tail_preserved(werr, 4, 6, 181.0, "dlarrd padded index werr tail");
        assert_int_tail_preserved(iblock, 4, 6, -187, "dlarrd padded index iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -197, "dlarrd padded index indexw tail");
        assert_double_tail_preserved(work, 16, 20, 211.0, "dlarrd padded index work tail");
        assert_int_tail_preserved(iwork, 12, 16, -207, "dlarrd padded index iwork tail");
    }

    TEST_CASE("Non-unit padded workspace layout reuses caller-provided split layout for full range");
    {
        char range = 'A';
        char order = 'E';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 4;
        double gers[12];
        double reltol = 1.0e-12;
        double d[6] = {43.0, 43.0, 43.0, 43.0, 43.0, 43.0};
        double e[6] = {-53.0, -53.0, -53.0, -53.0, -53.0, -53.0};
        double e2[6] = {73.0, 73.0, 73.0, 73.0, 73.0, 73.0};
        double pivmin = 1.0e-12;
        int nsplit = 2;
        int isplit[6] = {2, 4, -277, -277, -277, -277};
        int m = 0;
        double w[6];
        double werr[6];
        double wl = 0.0;
        double wu = 0.0;
        int iblock[6];
        int indexw[6];
        double work[20];
        int iwork[16];
        int info = -1;

        fill_split_matrix(d, e, e2);
        fill_double_buffer(gers, 12, 301.0);
        fill_double_buffer(w, 6, 271.0);
        fill_double_buffer(werr, 6, 281.0);
        fill_int_buffer(iblock, 6, -287);
        fill_int_buffer(indexw, 6, -297);
        fill_double_buffer(work, 20, 311.0);
        fill_int_buffer(iwork, 16, -307);

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd padded full info");
        ASSERT_EQ_INT(2, nsplit, "dlarrd padded full nsplit");
        ASSERT_EQ_INT(4, m, "dlarrd padded full count");
        ASSERT_EQ_DBL(dlarrd_block2_small(), w[0], 1.0e-10, "dlarrd padded full first eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block2_large(), w[1], 1.0e-10, "dlarrd padded full second eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block1_small(), w[2], 1.0e-10, "dlarrd padded full third eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block1_large(), w[3], 1.0e-10, "dlarrd padded full fourth eigenvalue");
        ASSERT_EQ_INT(2, iblock[0], "dlarrd padded full first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarrd padded full second block");
        ASSERT_EQ_INT(1, iblock[2], "dlarrd padded full third block");
        ASSERT_EQ_INT(1, iblock[3], "dlarrd padded full fourth block");
        ASSERT_EQ_INT(1, indexw[0], "dlarrd padded full first index");
        ASSERT_EQ_INT(2, indexw[1], "dlarrd padded full second index");
        ASSERT_EQ_INT(1, indexw[2], "dlarrd padded full third index");
        ASSERT_EQ_INT(2, indexw[3], "dlarrd padded full fourth index");
        ASSERT_EQ_DBL(0.5, wl, 1.0e-12, "dlarrd padded full wl");
        ASSERT_EQ_DBL(8.0, wu, 1.0e-12, "dlarrd padded full wu");
        assert_double_tail_preserved(d, 4, 6, 43.0, "dlarrd padded full d tail");
        assert_double_tail_preserved(e, 4, 6, -53.0, "dlarrd padded full e tail");
        assert_double_tail_preserved(e2, 4, 6, 73.0, "dlarrd padded full e2 tail");
        assert_double_tail_preserved(gers, 8, 12, 301.0, "dlarrd padded full gers tail");
        assert_int_tail_preserved(isplit, 2, 6, -277, "dlarrd padded full isplit tail");
        assert_double_tail_preserved(w, 4, 6, 271.0, "dlarrd padded full w tail");
        assert_double_tail_preserved(werr, 4, 6, 281.0, "dlarrd padded full werr tail");
        assert_int_tail_preserved(iblock, 4, 6, -287, "dlarrd padded full iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -297, "dlarrd padded full indexw tail");
        assert_double_tail_preserved(work, 16, 20, 311.0, "dlarrd padded full work tail");
        assert_int_tail_preserved(iwork, 12, 16, -307, "dlarrd padded full iwork tail");
    }
}

int main(void) {
    srand(42);
    test_dlarrd_basic_v2();
    print_test_summary("dlarrd_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
