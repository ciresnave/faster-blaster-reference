#include "../test_common.h"

#include <string.h>

extern void pshseqr(const char *job, const char *compz, int *n,
                    int *ilo, int *ihi,
                    float *h, int *ih, int *jh, int *desch,
                    float *wr, float *wi,
                    float *z, int *iz, int *jz, int *descz,
                    float *work, int *lwork, int *info);
extern void pshseqr_(const char *job, const char *compz, int *n,
                     int *ilo, int *ihi,
                     float *h, int *ih, int *jh, int *desch,
                     float *wr, float *wi,
                     float *z, int *iz, int *jz, int *descz,
                     float *work, int *lwork, int *info);

static void fill_pshseqr_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_pshseqr_matches_underscore_driver(void) {
    TEST_CASE("pshseqr matches pshseqr_ for a tiny Hessenberg QR problem");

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
    float direct_h[4] = {2.0F, 0.0F, 5.0F, 7.0F};
    float alias_h[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float direct_wr[2] = {0.0F, 0.0F};
    float direct_wi[2] = {0.0F, 0.0F};
    float alias_wr[2] = {0.0F, 0.0F};
    float alias_wi[2] = {0.0F, 0.0F};
    float direct_z[4] = {9.0F, 9.0F, 9.0F, 9.0F};
    float alias_z[4] = {9.0F, 9.0F, 9.0F, 9.0F};
    float direct_work[8] = {0.0F};
    float alias_work[8] = {0.0F};

    fill_pshseqr_desc(desch, 4700);
    fill_pshseqr_desc(descz, 4800);
    memcpy(alias_h, direct_h, sizeof(direct_h));

    pshseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ih, &jh, desch,
             direct_wr, direct_wi, direct_z, &iz, &jz, descz,
             direct_work, &lwork, &info_direct);
    pshseqr(&job, &compz, &n, &ilo, &ihi, alias_h, &ih, &jh, desch,
            alias_wr, alias_wi, alias_z, &iz, &jz, descz,
            alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "pshseqr info");
    ASSERT_TRUE(compare_float_array_ieee(alias_h, direct_h, 4, 1.0e-6F), "pshseqr h");
    ASSERT_TRUE(compare_float_array_ieee(alias_wr, direct_wr, 2, 1.0e-6F), "pshseqr wr");
    ASSERT_TRUE(compare_float_array_ieee(alias_wi, direct_wi, 2, 1.0e-6F), "pshseqr wi");
    ASSERT_TRUE(compare_float_array_ieee(alias_z, direct_z, 4, 1.0e-6F), "pshseqr z");
}

int main(void) {
    TEST_SUITE("pshseqr_basic");
    test_pshseqr_matches_underscore_driver();
    print_test_summary("pshseqr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}