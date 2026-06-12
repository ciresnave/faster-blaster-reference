/* Additional focused tests for slarre_ */
#include "../test_common.h"

extern void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                    float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w, float *werr,
                    float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork,
                    int *info);

static void slarre_fill_split_matrix(float *d, float *e, float *e2) {
    d[0] = 4.0F;
    d[1] = 7.0F;
    d[2] = 1.0F;
    d[3] = 2.0F;
    e[0] = 1.0F;
    e[1] = 0.0F;
    e[2] = 0.5F;
    e[3] = 0.0F;
    e2[0] = 1.0F;
    e2[1] = 0.0F;
    e2[2] = 0.25F;
    e2[3] = 0.0F;
}

static float slarre_block1_lo(void) {
    return 3.6972244F;
}

static float slarre_block2_hi(void) {
    return 2.2071068F;
}

static void assert_float_tail_preserved(const float *values, int start, int end, float expected, const char *label) {
    for (int index = start; index < end; ++index) {
        ASSERT_EQ_FLT(expected, values[index], 0.0F, label);
    }
}

static void assert_int_tail_preserved(const int *values, int start, int end, int expected, const char *label) {
    for (int index = start; index < end; ++index) {
        ASSERT_EQ_INT(expected, values[index], label);
    }
}

static void fill_float_buffer(float *values, int count, float value) {
    for (int index = 0; index < count; ++index) {
        values[index] = value;
    }
}

static void fill_int_buffer(int *values, int count, int value) {
    for (int index = 0; index < count; ++index) {
        values[index] = value;
    }
}

static void test_slarre_basic_v2(void) {
    TEST_SUITE("slarre_ basic v2");

    TEST_CASE("Non-unit padded workspace layout returns interval subset and preserves tail sentinels");
    {
        char range = 'V';
        int n = 4;
        float vl = 1.0F;
        float vu = 5.0F;
        int il = 1;
        int iu = 1;
        float d[6] = {31.0F, 31.0F, 31.0F, 31.0F, 31.0F, 31.0F};
        float e[6] = {-41.0F, -41.0F, -41.0F, -41.0F, -41.0F, -41.0F};
        float e2[6] = {61.0F, 61.0F, 61.0F, 61.0F, 61.0F, 61.0F};
        float rtol1 = 1.0e-5F;
        float rtol2 = 1.0e-5F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        float w[6];
        float werr[6];
        float wgap[6];
        int iblock[6];
        int indexw[6];
        float gers[12];
        float pivmin = 0.0F;
        float work[28];
        int iwork[24];
        int info = -1;

        slarre_fill_split_matrix(d, e, e2);
        fill_int_buffer(isplit, 6, -77);
        fill_float_buffer(w, 6, 71.0F);
        fill_float_buffer(werr, 6, 81.0F);
        fill_float_buffer(wgap, 6, 91.0F);
        fill_int_buffer(iblock, 6, -87);
        fill_int_buffer(indexw, 6, -97);
        fill_float_buffer(gers, 12, 101.0F);
        fill_float_buffer(work, 28, 111.0F);
        fill_int_buffer(iwork, 24, -107);

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre padded interval info");
        ASSERT_EQ_INT(2, m, "slarre padded interval count");
        ASSERT_EQ_INT(2, nsplit, "slarre padded interval split count");
        ASSERT_EQ_FLT(slarre_block1_lo(), w[0], 1.0e-5F, "slarre padded interval first value");
        ASSERT_EQ_FLT(slarre_block2_hi(), w[1], 1.0e-5F, "slarre padded interval second value");
        ASSERT_EQ_INT(1, iblock[0], "slarre padded interval first block");
        ASSERT_EQ_INT(2, iblock[1], "slarre padded interval second block");
        ASSERT_EQ_INT(1, indexw[0], "slarre padded interval first index");
        ASSERT_EQ_INT(2, indexw[1], "slarre padded interval second index");
        assert_float_tail_preserved(d, 4, 6, 31.0F, "slarre padded interval d tail");
        assert_float_tail_preserved(e, 4, 6, -41.0F, "slarre padded interval e tail");
        assert_float_tail_preserved(e2, 4, 6, 61.0F, "slarre padded interval e2 tail");
        assert_int_tail_preserved(isplit, 4, 6, -77, "slarre padded interval isplit tail");
        assert_float_tail_preserved(w, 4, 6, 71.0F, "slarre padded interval w tail");
        assert_float_tail_preserved(werr, 4, 6, 81.0F, "slarre padded interval werr tail");
        assert_float_tail_preserved(wgap, 4, 6, 91.0F, "slarre padded interval wgap tail");
        assert_int_tail_preserved(iblock, 4, 6, -87, "slarre padded interval iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -97, "slarre padded interval indexw tail");
        assert_float_tail_preserved(gers, 8, 12, 101.0F, "slarre padded interval gers tail");
        assert_float_tail_preserved(work, 24, 28, 111.0F, "slarre padded interval work tail");
        assert_int_tail_preserved(iwork, 20, 24, -107, "slarre padded interval iwork tail");
    }

    TEST_CASE("Non-unit padded workspace layout returns indexed subset and records pivmin");
    {
        char range = 'I';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float d[6] = {37.0F, 37.0F, 37.0F, 37.0F, 37.0F, 37.0F};
        float e[6] = {-47.0F, -47.0F, -47.0F, -47.0F, -47.0F, -47.0F};
        float e2[6] = {67.0F, 67.0F, 67.0F, 67.0F, 67.0F, 67.0F};
        float rtol1 = 1.0e-5F;
        float rtol2 = 1.0e-5F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        float w[6];
        float werr[6];
        float wgap[6];
        int iblock[6];
        int indexw[6];
        float gers[12];
        float pivmin = 0.0F;
        float work[28];
        int iwork[24];
        int info = -1;

        slarre_fill_split_matrix(d, e, e2);
        fill_int_buffer(isplit, 6, -177);
        fill_float_buffer(w, 6, 171.0F);
        fill_float_buffer(werr, 6, 181.0F);
        fill_float_buffer(wgap, 6, 191.0F);
        fill_int_buffer(iblock, 6, -187);
        fill_int_buffer(indexw, 6, -197);
        fill_float_buffer(gers, 12, 201.0F);
        fill_float_buffer(work, 28, 211.0F);
        fill_int_buffer(iwork, 24, -207);

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre padded index info");
        ASSERT_EQ_INT(2, m, "slarre padded index count");
        ASSERT_EQ_INT(2, nsplit, "slarre padded index split count");
        ASSERT_EQ_FLT(0.5F, pivmin, 1.0e-6F, "slarre padded index pivmin");
        ASSERT_EQ_FLT(slarre_block1_lo(), w[0], 1.0e-5F, "slarre padded index first value");
        ASSERT_EQ_FLT(slarre_block2_hi(), w[1], 1.0e-5F, "slarre padded index second value");
        ASSERT_EQ_INT(1, iblock[0], "slarre padded index first block");
        ASSERT_EQ_INT(2, iblock[1], "slarre padded index second block");
        ASSERT_EQ_INT(1, indexw[0], "slarre padded index first local index");
        ASSERT_EQ_INT(2, indexw[1], "slarre padded index second local index");
        ASSERT_EQ_INT(2, iwork[0], "slarre padded index iwork count");
        assert_float_tail_preserved(d, 4, 6, 37.0F, "slarre padded index d tail");
        assert_float_tail_preserved(e, 4, 6, -47.0F, "slarre padded index e tail");
        assert_float_tail_preserved(e2, 4, 6, 67.0F, "slarre padded index e2 tail");
        assert_int_tail_preserved(isplit, 4, 6, -177, "slarre padded index isplit tail");
        assert_float_tail_preserved(w, 4, 6, 171.0F, "slarre padded index w tail");
        assert_float_tail_preserved(werr, 4, 6, 181.0F, "slarre padded index werr tail");
        assert_float_tail_preserved(wgap, 4, 6, 191.0F, "slarre padded index wgap tail");
        assert_int_tail_preserved(iblock, 4, 6, -187, "slarre padded index iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -197, "slarre padded index indexw tail");
        assert_float_tail_preserved(gers, 8, 12, 201.0F, "slarre padded index gers tail");
        assert_float_tail_preserved(work, 24, 28, 211.0F, "slarre padded index work tail");
        assert_int_tail_preserved(iwork, 20, 24, -207, "slarre padded index iwork tail");
    }
}

int main(void) {
    srand(42);
    test_slarre_basic_v2();
    print_test_summary("slarre_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
