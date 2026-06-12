#include "../test_common.h"

#include <string.h>

extern void pdgeev(const char *jobvl, const char *jobvr, int *n,
                   double *a, int *ia, int *ja, int *desca,
                   double *wr, double *wi,
                   double *vl, int *ivl, int *jvl, int *descvl,
                   double *vr, int *ivr, int *jvr, int *descvr,
                   double *work, int *lwork, int *info);
extern void pdgeev_(const char *jobvl, const char *jobvr, int *n,
                    double *a, int *ia, int *ja, int *desca,
                    double *wr, double *wi,
                    double *vl, int *ivl, int *jvl, int *descvl,
                    double *vr, int *ivr, int *jvr, int *descvr,
                    double *work, int *lwork, int *info);

static void fill_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_pdgeev_matches_underscore_driver(void) {
    TEST_CASE("pdgeev matches pdgeev_ for a tiny nonsymmetric eigenproblem");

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
    double direct_a[4] = {2.0, 0.0, 1.0, 5.0};
    double alias_a[4];
    double direct_wr[2] = {0.0, 0.0};
    double direct_wi[2] = {0.0, 0.0};
    double alias_wr[2] = {0.0, 0.0};
    double alias_wi[2] = {0.0, 0.0};
    double direct_vl[4] = {0.0, 0.0, 0.0, 0.0};
    double direct_vr[4] = {0.0, 0.0, 0.0, 0.0};
    double alias_vl[4] = {0.0, 0.0, 0.0, 0.0};
    double alias_vr[4] = {0.0, 0.0, 0.0, 0.0};
    double direct_work[64] = {0.0};
    double alias_work[64] = {0.0};

    fill_desc(desca, 400);
    fill_desc(descvl, 500);
    fill_desc(descvr, 600);
    memcpy(alias_a, direct_a, sizeof(direct_a));

    pdgeev_(&jobvl, &jobvr, &n, direct_a, &ia, &ja, desca, direct_wr, direct_wi,
            direct_vl, &ivl, &jvl, descvl, direct_vr, &ivr, &jvr, descvr,
            direct_work, &lwork, &info_direct);
    pdgeev(&jobvl, &jobvr, &n, alias_a, &ia, &ja, desca, alias_wr, alias_wi,
           alias_vl, &ivl, &jvl, descvl, alias_vr, &ivr, &jvr, descvr,
           alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "pdgeev info");
    ASSERT_TRUE(compare_double_array_ieee(alias_a, direct_a, 4, 1.0e-12), "pdgeev a");
    ASSERT_TRUE(compare_double_array_ieee(alias_wr, direct_wr, 2, 1.0e-12), "pdgeev wr");
    ASSERT_TRUE(compare_double_array_ieee(alias_wi, direct_wi, 2, 1.0e-12), "pdgeev wi");
    ASSERT_TRUE(compare_double_array_ieee(alias_vl, direct_vl, 4, 1.0e-12), "pdgeev vl");
    ASSERT_TRUE(compare_double_array_ieee(alias_vr, direct_vr, 4, 1.0e-12), "pdgeev vr");
}

int main(void) {
    TEST_SUITE("pdgeev_basic");
    test_pdgeev_matches_underscore_driver();
    print_test_summary("pdgeev_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}