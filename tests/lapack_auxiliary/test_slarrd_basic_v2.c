/* Additional focused tests for slarrd_ */
#include "../test_common.h"
#include <math.h>

extern void slarrd_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, float *gers, const float *reltol, const float *d, const float *e, const float *e2,
                    const float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wl, float *wu,
                    int *iblock, int *indexw, float *work, int *iwork, int *info);

static float slarrd_block1_small(void) {
    return 0.5F * (11.0F - sqrtf(13.0F));
}

static float slarrd_block1_large(void) {
    return 0.5F * (11.0F + sqrtf(13.0F));
}

static float slarrd_block2_small(void) {
    return 0.5F * (3.0F - sqrtf(2.0F));
}

static float slarrd_block2_large(void) {
    return 0.5F * (3.0F + sqrtf(2.0F));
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

static void fill_split_matrix(float *d, float *e, float *e2) {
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

static void test_slarrd_basic_v2(void) {
    TEST_SUITE("slarrd_ basic v2");

    TEST_CASE("Non-unit padded workspace layout returns interval subset in eigenvalue order");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        float vl = 1.0F;
        float vu = 5.0F;
        int il = 0;
        int iu = 0;
        float gers[12];
        float reltol = 1.0e-5F;
        float d[6] = {31.0F, 31.0F, 31.0F, 31.0F, 31.0F, 31.0F};
        float e[6] = {-41.0F, -41.0F, -41.0F, -41.0F, -41.0F, -41.0F};
        float e2[6] = {61.0F, 61.0F, 61.0F, 61.0F, 61.0F, 61.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        float w[6];
        float werr[6];
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[6];
        int indexw[6];
        float work[20];
        int iwork[16];
        int info = -1;

        fill_split_matrix(d, e, e2);
        fill_float_buffer(gers, 12, 101.0F);
        fill_int_buffer(isplit, 6, -77);
        fill_float_buffer(w, 6, 71.0F);
        fill_float_buffer(werr, 6, 81.0F);
        fill_int_buffer(iblock, 6, -87);
        fill_int_buffer(indexw, 6, -97);
        fill_float_buffer(work, 20, 111.0F);
        fill_int_buffer(iwork, 16, -107);

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd padded interval info");
        ASSERT_EQ_INT(2, nsplit, "slarrd padded interval nsplit");
        ASSERT_EQ_INT(2, isplit[0], "slarrd padded interval split 1");
        ASSERT_EQ_INT(4, isplit[1], "slarrd padded interval split 2");
        ASSERT_EQ_INT(2, m, "slarrd padded interval count");
        ASSERT_EQ_FLT(slarrd_block2_large(), w[0], 1.0e-4F, "slarrd padded interval first eigenvalue");
        ASSERT_EQ_FLT(slarrd_block1_small(), w[1], 1.0e-4F, "slarrd padded interval second eigenvalue");
        ASSERT_EQ_INT(2, iblock[0], "slarrd padded interval first block");
        ASSERT_EQ_INT(1, iblock[1], "slarrd padded interval second block");
        ASSERT_EQ_INT(2, indexw[0], "slarrd padded interval first index");
        ASSERT_EQ_INT(1, indexw[1], "slarrd padded interval second index");
        ASSERT_EQ_FLT(vl, wl, 0.0F, "slarrd padded interval wl");
        ASSERT_EQ_FLT(vu, wu, 0.0F, "slarrd padded interval wu");
        ASSERT_TRUE(werr[0] >= pivmin && werr[1] >= pivmin, "slarrd padded interval error bounds populated");
        assert_float_tail_preserved(d, 4, 6, 31.0F, "slarrd padded interval d tail");
        assert_float_tail_preserved(e, 4, 6, -41.0F, "slarrd padded interval e tail");
        assert_float_tail_preserved(e2, 4, 6, 61.0F, "slarrd padded interval e2 tail");
        assert_float_tail_preserved(gers, 8, 12, 101.0F, "slarrd padded interval gers tail");
        assert_int_tail_preserved(isplit, 4, 6, -77, "slarrd padded interval isplit tail");
        assert_float_tail_preserved(w, 4, 6, 71.0F, "slarrd padded interval w tail");
        assert_float_tail_preserved(werr, 4, 6, 81.0F, "slarrd padded interval werr tail");
        assert_int_tail_preserved(iblock, 4, 6, -87, "slarrd padded interval iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -97, "slarrd padded interval indexw tail");
        assert_float_tail_preserved(work, 16, 20, 111.0F, "slarrd padded interval work tail");
        assert_int_tail_preserved(iwork, 12, 16, -107, "slarrd padded interval iwork tail");
    }

    TEST_CASE("Non-unit padded workspace layout returns indexed subset in block order");
    {
        char range = 'I';
        char order = 'B';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float gers[12];
        float reltol = 1.0e-5F;
        float d[6] = {37.0F, 37.0F, 37.0F, 37.0F, 37.0F, 37.0F};
        float e[6] = {-47.0F, -47.0F, -47.0F, -47.0F, -47.0F, -47.0F};
        float e2[6] = {67.0F, 67.0F, 67.0F, 67.0F, 67.0F, 67.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[6];
        int m = 0;
        float w[6];
        float werr[6];
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[6];
        int indexw[6];
        float work[20];
        int iwork[16];
        int info = -1;

        fill_split_matrix(d, e, e2);
        fill_float_buffer(gers, 12, 201.0F);
        fill_int_buffer(isplit, 6, -177);
        fill_float_buffer(w, 6, 171.0F);
        fill_float_buffer(werr, 6, 181.0F);
        fill_int_buffer(iblock, 6, -187);
        fill_int_buffer(indexw, 6, -197);
        fill_float_buffer(work, 20, 211.0F);
        fill_int_buffer(iwork, 16, -207);

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd padded index info");
        ASSERT_EQ_INT(2, m, "slarrd padded index count");
        ASSERT_EQ_FLT(slarrd_block1_small(), w[0], 1.0e-4F, "slarrd padded index first eigenvalue");
        ASSERT_EQ_FLT(slarrd_block2_large(), w[1], 1.0e-4F, "slarrd padded index second eigenvalue");
        ASSERT_EQ_INT(1, iblock[0], "slarrd padded index first block");
        ASSERT_EQ_INT(2, iblock[1], "slarrd padded index second block");
        ASSERT_EQ_INT(1, indexw[0], "slarrd padded index first local index");
        ASSERT_EQ_INT(2, indexw[1], "slarrd padded index second local index");
        ASSERT_TRUE(wl < slarrd_block2_large(), "slarrd padded index lower bound brackets selection");
        ASSERT_TRUE(wu > slarrd_block1_small(), "slarrd padded index upper bound brackets selection");
        assert_float_tail_preserved(d, 4, 6, 37.0F, "slarrd padded index d tail");
        assert_float_tail_preserved(e, 4, 6, -47.0F, "slarrd padded index e tail");
        assert_float_tail_preserved(e2, 4, 6, 67.0F, "slarrd padded index e2 tail");
        assert_float_tail_preserved(gers, 8, 12, 201.0F, "slarrd padded index gers tail");
        assert_int_tail_preserved(isplit, 4, 6, -177, "slarrd padded index isplit tail");
        assert_float_tail_preserved(w, 4, 6, 171.0F, "slarrd padded index w tail");
        assert_float_tail_preserved(werr, 4, 6, 181.0F, "slarrd padded index werr tail");
        assert_int_tail_preserved(iblock, 4, 6, -187, "slarrd padded index iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -197, "slarrd padded index indexw tail");
        assert_float_tail_preserved(work, 16, 20, 211.0F, "slarrd padded index work tail");
        assert_int_tail_preserved(iwork, 12, 16, -207, "slarrd padded index iwork tail");
    }

    TEST_CASE("Non-unit padded workspace layout reuses caller-provided split layout for full range");
    {
        char range = 'A';
        char order = 'E';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 4;
        float gers[12];
        float reltol = 1.0e-5F;
        float d[6] = {43.0F, 43.0F, 43.0F, 43.0F, 43.0F, 43.0F};
        float e[6] = {-53.0F, -53.0F, -53.0F, -53.0F, -53.0F, -53.0F};
        float e2[6] = {73.0F, 73.0F, 73.0F, 73.0F, 73.0F, 73.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 2;
        int isplit[6] = {2, 4, -277, -277, -277, -277};
        int m = 0;
        float w[6];
        float werr[6];
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[6];
        int indexw[6];
        float work[20];
        int iwork[16];
        int info = -1;

        fill_split_matrix(d, e, e2);
        fill_float_buffer(gers, 12, 301.0F);
        fill_float_buffer(w, 6, 271.0F);
        fill_float_buffer(werr, 6, 281.0F);
        fill_int_buffer(iblock, 6, -287);
        fill_int_buffer(indexw, 6, -297);
        fill_float_buffer(work, 20, 311.0F);
        fill_int_buffer(iwork, 16, -307);

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd padded full info");
        ASSERT_EQ_INT(2, nsplit, "slarrd padded full nsplit");
        ASSERT_EQ_INT(4, m, "slarrd padded full count");
        ASSERT_EQ_FLT(slarrd_block2_small(), w[0], 1.0e-4F, "slarrd padded full first eigenvalue");
        ASSERT_EQ_FLT(slarrd_block2_large(), w[1], 1.0e-4F, "slarrd padded full second eigenvalue");
        ASSERT_EQ_FLT(slarrd_block1_small(), w[2], 1.0e-4F, "slarrd padded full third eigenvalue");
        ASSERT_EQ_FLT(slarrd_block1_large(), w[3], 1.0e-4F, "slarrd padded full fourth eigenvalue");
        ASSERT_EQ_INT(2, iblock[0], "slarrd padded full first block");
        ASSERT_EQ_INT(2, iblock[1], "slarrd padded full second block");
        ASSERT_EQ_INT(1, iblock[2], "slarrd padded full third block");
        ASSERT_EQ_INT(1, iblock[3], "slarrd padded full fourth block");
        ASSERT_EQ_INT(1, indexw[0], "slarrd padded full first index");
        ASSERT_EQ_INT(2, indexw[1], "slarrd padded full second index");
        ASSERT_EQ_INT(1, indexw[2], "slarrd padded full third index");
        ASSERT_EQ_INT(2, indexw[3], "slarrd padded full fourth index");
        ASSERT_EQ_FLT(0.5F, wl, 1.0e-6F, "slarrd padded full wl");
        ASSERT_EQ_FLT(8.0F, wu, 1.0e-6F, "slarrd padded full wu");
        assert_float_tail_preserved(d, 4, 6, 43.0F, "slarrd padded full d tail");
        assert_float_tail_preserved(e, 4, 6, -53.0F, "slarrd padded full e tail");
        assert_float_tail_preserved(e2, 4, 6, 73.0F, "slarrd padded full e2 tail");
        assert_float_tail_preserved(gers, 8, 12, 301.0F, "slarrd padded full gers tail");
        assert_int_tail_preserved(isplit, 2, 6, -277, "slarrd padded full isplit tail");
        assert_float_tail_preserved(w, 4, 6, 271.0F, "slarrd padded full w tail");
        assert_float_tail_preserved(werr, 4, 6, 281.0F, "slarrd padded full werr tail");
        assert_int_tail_preserved(iblock, 4, 6, -287, "slarrd padded full iblock tail");
        assert_int_tail_preserved(indexw, 4, 6, -297, "slarrd padded full indexw tail");
        assert_float_tail_preserved(work, 16, 20, 311.0F, "slarrd padded full work tail");
        assert_int_tail_preserved(iwork, 12, 16, -307, "slarrd padded full iwork tail");
    }
}

int main(void) {
    srand(42);
    test_slarrd_basic_v2();
    print_test_summary("slarrd_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
