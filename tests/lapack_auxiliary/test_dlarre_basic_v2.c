/* Additional focused tests for dlarre_ */
#include "../test_common.h"

extern void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                    double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                    double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work,
                    int *iwork, int *info);

static void dlarre_fill_split_matrix(double *d, double *e, double *e2) {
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

static double dlarre_block1_lo(void) {
    return 3.6972243622680054;
}

static double dlarre_block2_hi(void) {
    return 2.2071067811865475;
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

static void test_dlarre_basic_v2(void) {
    TEST_SUITE("dlarre_ basic v2");

    TEST_CASE("Non-unit padded workspace layout returns interval subset and preserves tail sentinels");
    {
        char range = 'V';
        int n = 4;
        double vl = 1.0;
        double vu = 5.0;
        int il = 1;
        int iu = 1;
        double d[6] = {31.0, 31.0, 31.0, 31.0, 31.0, 31.0};
        double e[6] = {-41.0, -41.0, -41.0, -41.0, -41.0, -41.0};
        double e2[6] = {61.0, 61.0, 61.0, 61.0, 61.0, 61.0};
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        double w[6];
        double werr[6];
        double wgap[6];
        int iblock[6];
        int indexw[6];
        double gers[12];
        double pivmin = 0.0;
        double work[28];
        int iwork[24];
        int info = -1;

        dlarre_fill_split_matrix(d, e, e2);
        fill_int_buffer(isplit, 6, -77);
        fill_double_buffer(w, 6, 71.0);
        fill_double_buffer(werr, 6, 81.0);
        fill_double_buffer(wgap, 6, 91.0);
        fill_int_buffer(iblock, 6, -87);
        fill_int_buffer(indexw, 6, -97);
        fill_double_buffer(gers, 12, 101.0);
        fill_double_buffer(work, 28, 111.0);
        fill_int_buffer(iwork, 24, -107);

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre padded interval info");
        ASSERT_EQ_INT(2, m, "dlarre padded interval count");
        ASSERT_EQ_INT(2, nsplit, "dlarre padded interval split count");
        ASSERT_EQ_DBL(dlarre_block1_lo(), w[0], 1.0e-12, "dlarre padded interval first value");
        ASSERT_EQ_DBL(dlarre_block2_hi(), w[1], 1.0e-12, "dlarre padded interval second value");
        ASSERT_EQ_INT(1, iblock[0], "dlarre padded interval first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarre padded interval second block");
        ASSERT_EQ_INT(1, indexw[0], "dlarre padded interval first index");
        ASSERT_EQ_INT(2, indexw[1], "dlarre padded interval second index");
        assert_double_tail_preserved(d, 4, 6, 31.0, "dlarre padded interval d tail");
        assert_double_tail_preserved(e, 4, 6, -41.0, "dlarre padded interval e tail");
        assert_double_tail_preserved(e2, 4, 6, 61.0, "dlarre padded interval e2 tail");
        assert_int_tail_preserved(isplit, 4, 6, -77, "dlarre padded interval isplit tail");
        assert_double_tail_preserved(w, 4, 6, 71.0, "dlarre padded interval w tail");
        assert_double_tail_preserved(werr, 4, 6, 81.0, "dlarre padded interval werr tail");
        assert_double_tail_preserved(wgap, 4, 6, 91.0, "dlarre padded interval wgap tail");
        assert_int_tail_preserved(iblock, 4, 6, -87, "dlarre padded interval iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -97, "dlarre padded interval indexw tail");
        assert_double_tail_preserved(gers, 8, 12, 101.0, "dlarre padded interval gers tail");
        assert_double_tail_preserved(work, 24, 28, 111.0, "dlarre padded interval work tail");
        assert_int_tail_preserved(iwork, 20, 24, -107, "dlarre padded interval iwork tail");
    }

    TEST_CASE("Non-unit padded workspace layout returns indexed subset and records pivmin");
    {
        char range = 'I';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double d[6] = {37.0, 37.0, 37.0, 37.0, 37.0, 37.0};
        double e[6] = {-47.0, -47.0, -47.0, -47.0, -47.0, -47.0};
        double e2[6] = {67.0, 67.0, 67.0, 67.0, 67.0, 67.0};
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        double w[6];
        double werr[6];
        double wgap[6];
        int iblock[6];
        int indexw[6];
        double gers[12];
        double pivmin = 0.0;
        double work[28];
        int iwork[24];
        int info = -1;

        dlarre_fill_split_matrix(d, e, e2);
        fill_int_buffer(isplit, 6, -177);
        fill_double_buffer(w, 6, 171.0);
        fill_double_buffer(werr, 6, 181.0);
        fill_double_buffer(wgap, 6, 191.0);
        fill_int_buffer(iblock, 6, -187);
        fill_int_buffer(indexw, 6, -197);
        fill_double_buffer(gers, 12, 201.0);
        fill_double_buffer(work, 28, 211.0);
        fill_int_buffer(iwork, 24, -207);

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre padded index info");
        ASSERT_EQ_INT(2, m, "dlarre padded index count");
        ASSERT_EQ_INT(2, nsplit, "dlarre padded index split count");
        ASSERT_EQ_DBL(0.5, pivmin, 1.0e-12, "dlarre padded index pivmin");
        ASSERT_EQ_DBL(dlarre_block1_lo(), w[0], 1.0e-12, "dlarre padded index first value");
        ASSERT_EQ_DBL(dlarre_block2_hi(), w[1], 1.0e-12, "dlarre padded index second value");
        ASSERT_EQ_INT(1, iblock[0], "dlarre padded index first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarre padded index second block");
        ASSERT_EQ_INT(1, indexw[0], "dlarre padded index first local index");
        ASSERT_EQ_INT(2, indexw[1], "dlarre padded index second local index");
        ASSERT_EQ_INT(2, iwork[0], "dlarre padded index iwork count");
        assert_double_tail_preserved(d, 4, 6, 37.0, "dlarre padded index d tail");
        assert_double_tail_preserved(e, 4, 6, -47.0, "dlarre padded index e tail");
        assert_double_tail_preserved(e2, 4, 6, 67.0, "dlarre padded index e2 tail");
        assert_int_tail_preserved(isplit, 4, 6, -177, "dlarre padded index isplit tail");
        assert_double_tail_preserved(w, 4, 6, 171.0, "dlarre padded index w tail");
        assert_double_tail_preserved(werr, 4, 6, 181.0, "dlarre padded index werr tail");
        assert_double_tail_preserved(wgap, 4, 6, 191.0, "dlarre padded index wgap tail");
        assert_int_tail_preserved(iblock, 4, 6, -187, "dlarre padded index iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -197, "dlarre padded index indexw tail");
        assert_double_tail_preserved(gers, 8, 12, 201.0, "dlarre padded index gers tail");
        assert_double_tail_preserved(work, 24, 28, 211.0, "dlarre padded index work tail");
        assert_int_tail_preserved(iwork, 20, 24, -207, "dlarre padded index iwork tail");
    }
}

int main(void) {
    srand(42);
    test_dlarre_basic_v2();
    print_test_summary("dlarre_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
