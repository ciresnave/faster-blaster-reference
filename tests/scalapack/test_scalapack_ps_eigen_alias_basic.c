#include "../test_common.h"

#include <math.h>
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

extern void psggevx(const char *balanc, const char *jobvl, const char *jobvr,
                    const char *sense, int *n,
                    float *a, int *ia, int *ja, int *desca,
                    float *b, int *ib, int *jb, int *descb,
                    float *alphar, float *alphai, float *beta,
                    float *vl, int *ilvl, int *jvl, int *descvl,
                    float *vr, int *ilvr, int *jvr, int *descvr,
                    int *ilo, int *ihi,
                    float *lscale, float *rscale,
                    float *abnrm, float *bbnrm,
                    float *rconde, float *rcondv,
                    float *work, int *lwork,
                    int *iwork, int *bwork, int *info);
extern void psggevx_(const char *balanc, const char *jobvl, const char *jobvr,
                     const char *sense, int *n,
                     float *a, int *ia, int *ja, int *desca,
                     float *b, int *ib, int *jb, int *descb,
                     float *alphar, float *alphai, float *beta,
                     float *vl, int *ilvl, int *jvl, int *descvl,
                     float *vr, int *ilvr, int *jvr, int *descvr,
                     int *ilo, int *ihi,
                     float *lscale, float *rscale,
                     float *abnrm, float *bbnrm,
                     float *rconde, float *rcondv,
                     float *work, int *lwork,
                     int *iwork, int *bwork, int *info);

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

static void fill_desc(int *desc, int base) {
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

    fill_desc(desca, 400);
    fill_desc(descvl, 500);
    fill_desc(descvr, 600);
    memcpy(alias_a, direct_a, sizeof(direct_a));

    psgeev_(&jobvl, &jobvr, &n, direct_a, &ia, &ja, desca, direct_wr, direct_wi, direct_vl, &ivl, &jvl, descvl,
            direct_vr, &ivr, &jvr, descvr, direct_work, &lwork, &info_direct);
    psgeev(&jobvl, &jobvr, &n, alias_a, &ia, &ja, desca, alias_wr, alias_wi, alias_vl, &ivl, &jvl, descvl,
           alias_vr, &ivr, &jvr, descvr, alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "psgeev info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a, direct_a, 4, 1.0e-6F), "psgeev a");
    ASSERT_TRUE(compare_float_array_ieee(alias_wr, direct_wr, 2, 1.0e-6F), "psgeev wr");
    ASSERT_TRUE(compare_float_array_ieee(alias_wi, direct_wi, 2, 1.0e-6F), "psgeev wi");
    ASSERT_TRUE(compare_float_array_ieee(alias_vl, direct_vl, 4, 1.0e-6F), "psgeev vl");
    ASSERT_TRUE(compare_float_array_ieee(alias_vr, direct_vr, 4, 1.0e-6F), "psgeev vr");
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

    fill_desc(desca, 1700);
    fill_desc(descb, 1800);
    fill_desc(descvl, 1900);
    fill_desc(descvr, 2000);
    memcpy(alias_a, direct_a, sizeof(direct_a));
    memcpy(alias_b, direct_b, sizeof(direct_b));

    psggev_(&jobvl, &jobvr, &n, direct_a, &ia, &ja, desca, direct_b, &ib, &jb, descb, direct_alphar,
            direct_alphai, direct_beta, direct_vl, &ilvl, &jvl, descvl, direct_vr, &ilvr, &jvr, descvr,
            direct_work, &lwork, &info_direct);
    psggev(&jobvl, &jobvr, &n, alias_a, &ia, &ja, desca, alias_b, &ib, &jb, descb, alias_alphar, alias_alphai,
           alias_beta, alias_vl, &ilvl, &jvl, descvl, alias_vr, &ilvr, &jvr, descvr, alias_work, &lwork,
           &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "psggev info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a, direct_a, 1, 1.0e-6F), "psggev a");
    ASSERT_TRUE(compare_float_array_ieee(alias_b, direct_b, 1, 1.0e-6F), "psggev b");
    ASSERT_TRUE(compare_float_array_ieee(alias_alphar, direct_alphar, 1, 1.0e-6F), "psggev alphar");
    ASSERT_TRUE(compare_float_array_ieee(alias_alphai, direct_alphai, 1, 1.0e-6F), "psggev alphai");
    ASSERT_TRUE(compare_float_array_ieee(alias_beta, direct_beta, 1, 1.0e-6F), "psggev beta");
    ASSERT_TRUE(compare_float_array_ieee(alias_vl, direct_vl, 1, 1.0e-6F), "psggev vl");
    ASSERT_TRUE(compare_float_array_ieee(alias_vr, direct_vr, 1, 1.0e-6F), "psggev vr");
}

static void test_psggevx_matches_underscore_driver(void) {
    TEST_CASE("psggevx matches psggevx_ for a tiny expert generalized eigenproblem");

    char balanc = 'N';
    char jobvl = 'N';
    char jobvr = 'N';
    char sense = 'N';
    int n = 1;
    int lwork = 8;
    int info_direct = 0;
    int info_alias = 0;
    int ilo_direct = 0;
    int ihi_direct = 0;
    int ilo_alias = 0;
    int ihi_alias = 0;
    int ia = 3;
    int ja = 6;
    int ib = 9;
    int jb = 12;
    int ilvl = 15;
    int jvl = 18;
    int ilvr = 21;
    int jvr = 24;
    int desca[9];
    int descb[9];
    int descvl[9];
    int descvr[9];
    int direct_iwork[1] = {0};
    int alias_iwork[1] = {0};
    int direct_bwork[1] = {0};
    int alias_bwork[1] = {0};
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
    float direct_lscale[1] = {0.0F};
    float direct_rscale[1] = {0.0F};
    float alias_lscale[1] = {0.0F};
    float alias_rscale[1] = {0.0F};
    float direct_rconde[1] = {0.0F};
    float direct_rcondv[1] = {0.0F};
    float alias_rconde[1] = {0.0F};
    float alias_rcondv[1] = {0.0F};
    float direct_abnrm = 0.0F;
    float direct_bbnrm = 0.0F;
    float alias_abnrm = 0.0F;
    float alias_bbnrm = 0.0F;
    float direct_work[8] = {0.0F};
    float alias_work[8] = {0.0F};

    fill_desc(desca, 3300);
    fill_desc(descb, 3400);
    fill_desc(descvl, 3500);
    fill_desc(descvr, 3600);
    memcpy(alias_a, direct_a, sizeof(direct_a));
    memcpy(alias_b, direct_b, sizeof(direct_b));

    psggevx_(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &ia, &ja, desca, direct_b, &ib, &jb, descb,
             direct_alphar, direct_alphai, direct_beta, direct_vl, &ilvl, &jvl, descvl, direct_vr, &ilvr, &jvr,
             descvr, &ilo_direct, &ihi_direct, direct_lscale, direct_rscale, &direct_abnrm, &direct_bbnrm,
             direct_rconde, direct_rcondv, direct_work, &lwork, direct_iwork, direct_bwork, &info_direct);
    psggevx(&balanc, &jobvl, &jobvr, &sense, &n, alias_a, &ia, &ja, desca, alias_b, &ib, &jb, descb, alias_alphar,
            alias_alphai, alias_beta, alias_vl, &ilvl, &jvl, descvl, alias_vr, &ilvr, &jvr, descvr, &ilo_alias,
            &ihi_alias, alias_lscale, alias_rscale, &alias_abnrm, &alias_bbnrm, alias_rconde, alias_rcondv,
            alias_work, &lwork, alias_iwork, alias_bwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "psggevx info");
    ASSERT_EQ_INT(ilo_alias, ilo_direct, "psggevx ilo");
    ASSERT_EQ_INT(ihi_alias, ihi_direct, "psggevx ihi");
    ASSERT_TRUE(compare_float_array_ieee(alias_a, direct_a, 1, 1.0e-6F), "psggevx a");
    ASSERT_TRUE(compare_float_array_ieee(alias_b, direct_b, 1, 1.0e-6F), "psggevx b");
    ASSERT_TRUE(compare_float_array_ieee(alias_alphar, direct_alphar, 1, 1.0e-6F), "psggevx alphar");
    ASSERT_TRUE(compare_float_array_ieee(alias_alphai, direct_alphai, 1, 1.0e-6F), "psggevx alphai");
    ASSERT_TRUE(compare_float_array_ieee(alias_beta, direct_beta, 1, 1.0e-6F), "psggevx beta");
    ASSERT_TRUE(compare_float_array_ieee(alias_lscale, direct_lscale, 1, 1.0e-6F), "psggevx lscale");
    ASSERT_TRUE(compare_float_array_ieee(alias_rscale, direct_rscale, 1, 1.0e-6F), "psggevx rscale");
    ASSERT_TRUE(compare_float_array_ieee(alias_rconde, direct_rconde, 1, 1.0e-6F), "psggevx rconde");
    ASSERT_TRUE(compare_float_array_ieee(alias_rcondv, direct_rcondv, 1, 1.0e-6F), "psggevx rcondv");
    ASSERT_TRUE(fabsf(alias_abnrm - direct_abnrm) <= 1.0e-6F, "psggevx abnrm");
    ASSERT_TRUE(fabsf(alias_bbnrm - direct_bbnrm) <= 1.0e-6F, "psggevx bbnrm");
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

    fill_desc(desch, 4700);
    fill_desc(descz, 4800);
    memcpy(alias_h, direct_h, sizeof(direct_h));

    pshseqr_(&job, &compz, &n, &ilo, &ihi, direct_h, &ih, &jh, desch, direct_wr, direct_wi, direct_z, &iz, &jz,
             descz, direct_work, &lwork, &info_direct);
    pshseqr(&job, &compz, &n, &ilo, &ihi, alias_h, &ih, &jh, desch, alias_wr, alias_wi, alias_z, &iz, &jz, descz,
            alias_work, &lwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "pshseqr info");
    ASSERT_TRUE(compare_float_array_ieee(alias_h, direct_h, 4, 1.0e-6F), "pshseqr h");
    ASSERT_TRUE(compare_float_array_ieee(alias_wr, direct_wr, 2, 1.0e-6F), "pshseqr wr");
    ASSERT_TRUE(compare_float_array_ieee(alias_wi, direct_wi, 2, 1.0e-6F), "pshseqr wi");
    ASSERT_TRUE(compare_float_array_ieee(alias_z, direct_z, 4, 1.0e-6F), "pshseqr z");
}

int main(void) {
    TEST_SUITE("scalapack_ps_eigen_alias_basic");
    test_psgeev_matches_underscore_driver();
    test_psggev_matches_underscore_driver();
    test_psggevx_matches_underscore_driver();
    test_pshseqr_matches_underscore_driver();
    print_test_summary("scalapack_ps_eigen_alias_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}