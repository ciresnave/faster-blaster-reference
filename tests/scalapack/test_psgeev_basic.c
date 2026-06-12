#include "../test_common.h"

#include <string.h>

extern void psgeev(const char *jobvl, const char *jobvr, int *n,
                   float *a, int *ia, int *ja, int *desca,
                   float *wr, float *wi,
                   float *vl, int *ivl, int *jvl, int *descvl,
                   float *vr, int *ivr, int *jvr, int *descvr,
                   float *work, int *lwork, int *info);
extern void psgeev_(const char *jobvl, const char *jobvr, int *n,
                    float *a, int *ia, int *ja, int *desca,
                    float *wr, float *wi,
                    float *vl, int *ivl, int *jvl, int *descvl,
                    float *vr, int *ivr, int *jvr, int *descvr,
                    float *work, int *lwork, int *info);

static void fill_psgeev_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_psgeev_matches_underscore_driver(void) {
    TEST_CASE("psgeev matches psgeev_ for a tiny nonsymmetric eigenproblem");

    char jobvl = 'V';
    char jobvr = 'V';
    int n = 2;
    int lwork = 64;
    int info_direct = 0;
    int info_alias = 0;
    int ia = 2;
    int ja = 4;
    int ivl = 6;
    int jvl = 8;
    int ivr = 10;
    int jvr = 12;
    int desca[9];
    int descvl[9];
    int descvr[9];
    float direct_a[4] = {2.0F, 0.0F, 1.0F, 5.0F};
    float alias_a[4];
    float direct_wr[2] = {0.0F, 0.0F};
    float direct_wi[2] = {0.0F, 0.0F};
    float alias_wr[2] = {0.0F, 0.0F};
    float alias_wi[2] = {0.0F, 0.0F};
    float direct_vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float direct_vr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float alias_vl[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float alias_vr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float direct_work[64] = {0.0F};
    float alias_work[64] = {0.0F};

    fill_psgeev_desc(desca, 400);
    fill_psgeev_desc(descvl, 500);
    fill_psgeev_desc(descvr, 600);
    memcpy(alias_a, direct_a, sizeof(direct_a));

    psgeev_(&jobvl, &jobvr, &n, direct_a, &ia, &ja, desca, direct_wr, direct_wi,
            direct_vl, &ivl, &jvl, descvl, direct_vr, &ivr, &jvr, descvr,
            direct_work, &lwork, &info_direct);
    psgeev(&jobvl, &jobvr, &n, alias_a, &ia, &ja, desca, alias_wr, alias_wi,
           alias_vl, &ivl, &jvl, descvl, alias_vr, &ivr, &jvr, descvr,
           alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "psgeev info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a, direct_a, 4, 1.0e-6F), "psgeev a");
    ASSERT_TRUE(compare_float_array_ieee(alias_wr, direct_wr, 2, 1.0e-6F), "psgeev wr");
    ASSERT_TRUE(compare_float_array_ieee(alias_wi, direct_wi, 2, 1.0e-6F), "psgeev wi");
    ASSERT_TRUE(compare_float_array_ieee(alias_vl, direct_vl, 4, 1.0e-6F), "psgeev vl");
    ASSERT_TRUE(compare_float_array_ieee(alias_vr, direct_vr, 4, 1.0e-6F), "psgeev vr");
}

int main(void) {
    TEST_SUITE("psgeev_basic");
    test_psgeev_matches_underscore_driver();
    print_test_summary("psgeev_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}