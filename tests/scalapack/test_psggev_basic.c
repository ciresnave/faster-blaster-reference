#include "../test_common.h"

#include <string.h>

extern void psggev(const char *jobvl, const char *jobvr, int *n,
                   float *a, int *ia, int *ja, int *desca,
                   float *b, int *ib, int *jb, int *descb,
                   float *alphar, float *alphai, float *beta,
                   float *vl, int *ilvl, int *jvl, int *descvl,
                   float *vr, int *ilvr, int *jvr, int *descvr,
                   float *work, int *lwork, int *info);
extern void psggev_(const char *jobvl, const char *jobvr, int *n,
                    float *a, int *ia, int *ja, int *desca,
                    float *b, int *ib, int *jb, int *descb,
                    float *alphar, float *alphai, float *beta,
                    float *vl, int *ilvl, int *jvl, int *descvl,
                    float *vr, int *ilvr, int *jvr, int *descvr,
                    float *work, int *lwork, int *info);

static void fill_psggev_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_psggev_matches_underscore_driver(void) {
    TEST_CASE("psggev matches psggev_ for a tiny generalized eigenproblem");

    char jobvl = 'V';
    char jobvr = 'V';
    int n = 1;
    int lwork = 8;
    int info_direct = 0;
    int info_alias = 0;
    int ia = 2;
    int ja = 4;
    int ib = 6;
    int jb = 8;
    int ilvl = 10;
    int jvl = 12;
    int ilvr = 14;
    int jvr = 16;
    int desca[9];
    int descb[9];
    int descvl[9];
    int descvr[9];
    float direct_a[1] = {6.0F};
    float direct_b[1] = {2.0F};
    float alias_a[1] = {0.0F};
    float alias_b[1] = {0.0F};
    float direct_alphar[1] = {0.0F};
    float direct_alphai[1] = {0.0F};
    float direct_beta[1] = {0.0F};
    float alias_alphar[1] = {0.0F};
    float alias_alphai[1] = {0.0F};
    float alias_beta[1] = {0.0F};
    float direct_vl[1] = {0.0F};
    float direct_vr[1] = {0.0F};
    float alias_vl[1] = {0.0F};
    float alias_vr[1] = {0.0F};
    float direct_work[8] = {0.0F};
    float alias_work[8] = {0.0F};

    fill_psggev_desc(desca, 1700);
    fill_psggev_desc(descb, 1800);
    fill_psggev_desc(descvl, 1900);
    fill_psggev_desc(descvr, 2000);
    memcpy(alias_a, direct_a, sizeof(direct_a));
    memcpy(alias_b, direct_b, sizeof(direct_b));

    psggev_(&jobvl, &jobvr, &n, direct_a, &ia, &ja, desca, direct_b, &ib, &jb, descb,
            direct_alphar, direct_alphai, direct_beta, direct_vl, &ilvl, &jvl, descvl,
            direct_vr, &ilvr, &jvr, descvr, direct_work, &lwork, &info_direct);
    psggev(&jobvl, &jobvr, &n, alias_a, &ia, &ja, desca, alias_b, &ib, &jb, descb,
           alias_alphar, alias_alphai, alias_beta, alias_vl, &ilvl, &jvl, descvl,
           alias_vr, &ilvr, &jvr, descvr, alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "psggev info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a, direct_a, 1, 1.0e-6F), "psggev a");
    ASSERT_TRUE(compare_float_array_ieee(alias_b, direct_b, 1, 1.0e-6F), "psggev b");
    ASSERT_TRUE(compare_float_array_ieee(alias_alphar, direct_alphar, 1, 1.0e-6F), "psggev alphar");
    ASSERT_TRUE(compare_float_array_ieee(alias_alphai, direct_alphai, 1, 1.0e-6F), "psggev alphai");
    ASSERT_TRUE(compare_float_array_ieee(alias_beta, direct_beta, 1, 1.0e-6F), "psggev beta");
    ASSERT_TRUE(compare_float_array_ieee(alias_vl, direct_vl, 1, 1.0e-6F), "psggev vl");
    ASSERT_TRUE(compare_float_array_ieee(alias_vr, direct_vr, 1, 1.0e-6F), "psggev vr");
}

int main(void) {
    TEST_SUITE("psggev_basic");
    test_psggev_matches_underscore_driver();
    print_test_summary("psggev_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}