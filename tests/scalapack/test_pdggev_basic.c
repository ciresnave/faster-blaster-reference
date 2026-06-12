#include "../test_common.h"

#include <string.h>

extern void pdggev(const char *jobvl, const char *jobvr, int *n,
                   double *a, int *ia, int *ja, int *desca,
                   double *b, int *ib, int *jb, int *descb,
                   double *alphar, double *alphai, double *beta,
                   double *vl, int *ilvl, int *jvl, int *descvl,
                   double *vr, int *ilvr, int *jvr, int *descvr,
                   double *work, int *lwork, int *info);
extern void pdggev_(const char *jobvl, const char *jobvr, int *n,
                    double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb,
                    double *alphar, double *alphai, double *beta,
                    double *vl, int *ilvl, int *jvl, int *descvl,
                    double *vr, int *ilvr, int *jvr, int *descvr,
                    double *work, int *lwork, int *info);

static void fill_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_pdggev_matches_underscore_driver(void) {
    TEST_CASE("pdggev matches pdggev_ for a tiny generalized eigenproblem");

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
    double direct_a[1] = {6.0};
    double direct_b[1] = {2.0};
    double alias_a[1] = {0.0};
    double alias_b[1] = {0.0};
    double direct_alphar[1] = {0.0};
    double direct_alphai[1] = {0.0};
    double direct_beta[1] = {0.0};
    double alias_alphar[1] = {0.0};
    double alias_alphai[1] = {0.0};
    double alias_beta[1] = {0.0};
    double direct_vl[1] = {0.0};
    double direct_vr[1] = {0.0};
    double alias_vl[1] = {0.0};
    double alias_vr[1] = {0.0};
    double direct_work[8] = {0.0};
    double alias_work[8] = {0.0};

    fill_desc(desca, 1700);
    fill_desc(descb, 1800);
    fill_desc(descvl, 1900);
    fill_desc(descvr, 2000);
    memcpy(alias_a, direct_a, sizeof(direct_a));
    memcpy(alias_b, direct_b, sizeof(direct_b));

    pdggev_(&jobvl, &jobvr, &n, direct_a, &ia, &ja, desca, direct_b, &ib, &jb, descb,
            direct_alphar, direct_alphai, direct_beta, direct_vl, &ilvl, &jvl, descvl,
            direct_vr, &ilvr, &jvr, descvr, direct_work, &lwork, &info_direct);
    pdggev(&jobvl, &jobvr, &n, alias_a, &ia, &ja, desca, alias_b, &ib, &jb, descb,
           alias_alphar, alias_alphai, alias_beta, alias_vl, &ilvl, &jvl, descvl,
           alias_vr, &ilvr, &jvr, descvr, alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "pdggev info");
    ASSERT_TRUE(compare_double_array_ieee(alias_a, direct_a, 1, 1.0e-12), "pdggev a");
    ASSERT_TRUE(compare_double_array_ieee(alias_b, direct_b, 1, 1.0e-12), "pdggev b");
    ASSERT_TRUE(compare_double_array_ieee(alias_alphar, direct_alphar, 1, 1.0e-12), "pdggev alphar");
    ASSERT_TRUE(compare_double_array_ieee(alias_alphai, direct_alphai, 1, 1.0e-12), "pdggev alphai");
    ASSERT_TRUE(compare_double_array_ieee(alias_beta, direct_beta, 1, 1.0e-12), "pdggev beta");
    ASSERT_TRUE(compare_double_array_ieee(alias_vl, direct_vl, 1, 1.0e-12), "pdggev vl");
    ASSERT_TRUE(compare_double_array_ieee(alias_vr, direct_vr, 1, 1.0e-12), "pdggev vr");
}

int main(void) {
    TEST_SUITE("pdggev_basic");
    test_pdggev_matches_underscore_driver();
    print_test_summary("pdggev_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}