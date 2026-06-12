#include "../test_common.h"

#include <string.h>

extern void pdhseqr(const char *job, const char *compz, int *n,
                    int *ilo, int *ihi,
                    double *h, int *ih, int *jh, int *desch,
                    double *wr, double *wi,
                    double *z, int *iz, int *jz, int *descz,
                    double *work, int *lwork, int *info);
extern void pdhseqr_(const char *job, const char *compz, int *n,
                     int *ilo, int *ihi,
                     double *h, int *ih, int *jh, int *desch,
                     double *wr, double *wi,
                     double *z, int *iz, int *jz, int *descz,
                     double *work, int *lwork, int *info);

static void fill_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_pdhseqr_matches_underscore_driver(void) {
    TEST_CASE("pdhseqr matches pdhseqr_ for a tiny Hessenberg QR problem");

    char job = 'S';
    char compz = 'I';
    int n = 2;
    int ilo = 1;
    int ihi = 2;
    int lwork = 8;
    int info_direct = 0;
    int info_alias = 0;
    int ih = 2;
    int jh = 4;
    int iz = 6;
    int jz = 8;
    int desch[9];
    int descz[9];
    double direct_h[4] = {2.0, 0.0, 5.0, 7.0};
    double alias_h[4] = {0.0, 0.0, 0.0, 0.0};
    double direct_wr[2] = {0.0, 0.0};
    double direct_wi[2] = {0.0, 0.0};
    double alias_wr[2] = {0.0, 0.0};
    double alias_wi[2] = {0.0, 0.0};
    double direct_z[4] = {9.0, 9.0, 9.0, 9.0};
    double alias_z[4] = {9.0, 9.0, 9.0, 9.0};
    double direct_work[8] = {0.0};
    double alias_work[8] = {0.0};

    fill_desc(desch, 4700);
    fill_desc(descz, 4800);
    memcpy(alias_h, direct_h, sizeof(direct_h));

    pdhseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ih, &jh, desch,
             direct_wr, direct_wi, direct_z, &iz, &jz, descz,
             direct_work, &lwork, &info_direct);
    pdhseqr(&job, &compz, &n, &ilo, &ihi, alias_h, &ih, &jh, desch,
            alias_wr, alias_wi, alias_z, &iz, &jz, descz,
            alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "pdhseqr info");
    ASSERT_TRUE(compare_double_array_ieee(alias_h, direct_h, 4, 1.0e-12), "pdhseqr h");
    ASSERT_TRUE(compare_double_array_ieee(alias_wr, direct_wr, 2, 1.0e-12), "pdhseqr wr");
    ASSERT_TRUE(compare_double_array_ieee(alias_wi, direct_wi, 2, 1.0e-12), "pdhseqr wi");
    ASSERT_TRUE(compare_double_array_ieee(alias_z, direct_z, 4, 1.0e-12), "pdhseqr z");
}

int main(void) {
    TEST_SUITE("pdhseqr_basic");
    test_pdhseqr_matches_underscore_driver();
    print_test_summary("pdhseqr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}