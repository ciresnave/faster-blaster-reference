#include "../test_common.h"

#include <math.h>
#include <string.h>

extern void pdggevx(const char *balanc, const char *jobvl, const char *jobvr,
                    const char *sense, int *n,
                    double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb,
                    double *alphar, double *alphai, double *beta,
                    double *vl, int *ilvl, int *jvl, int *descvl,
                    double *vr, int *ilvr, int *jvr, int *descvr,
                    int *ilo, int *ihi,
                    double *lscale, double *rscale,
                    double *abnrm, double *bbnrm,
                    double *rconde, double *rcondv,
                    double *work, int *lwork,
                    int *iwork, int *bwork, int *info);
extern void pdggevx_(const char *balanc, const char *jobvl, const char *jobvr,
                     const char *sense, int *n,
                     double *a, int *ia, int *ja, int *desca,
                     double *b, int *ib, int *jb, int *descb,
                     double *alphar, double *alphai, double *beta,
                     double *vl, int *ilvl, int *jvl, int *descvl,
                     double *vr, int *ilvr, int *jvr, int *descvr,
                     int *ilo, int *ihi,
                     double *lscale, double *rscale,
                     double *abnrm, double *bbnrm,
                     double *rconde, double *rcondv,
                     double *work, int *lwork,
                     int *iwork, int *bwork, int *info);

static void fill_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static void test_pdggevx_matches_underscore_driver(void) {
    TEST_CASE("pdggevx matches pdggevx_ for a tiny expert generalized eigenproblem");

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
    double direct_lscale[1] = {0.0};
    double direct_rscale[1] = {0.0};
    double alias_lscale[1] = {0.0};
    double alias_rscale[1] = {0.0};
    double direct_rconde[1] = {0.0};
    double direct_rcondv[1] = {0.0};
    double alias_rconde[1] = {0.0};
    double alias_rcondv[1] = {0.0};
    double direct_abnrm = 0.0;
    double direct_bbnrm = 0.0;
    double alias_abnrm = 0.0;
    double alias_bbnrm = 0.0;
    double direct_work[8] = {0.0};
    double alias_work[8] = {0.0};

    fill_desc(desca, 3300);
    fill_desc(descb, 3400);
    fill_desc(descvl, 3500);
    fill_desc(descvr, 3600);
    memcpy(alias_a, direct_a, sizeof(direct_a));
    memcpy(alias_b, direct_b, sizeof(direct_b));

    pdggevx_(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &ia, &ja, desca,
             direct_b, &ib, &jb, descb, direct_alphar, direct_alphai, direct_beta,
             direct_vl, &ilvl, &jvl, descvl, direct_vr, &ilvr, &jvr, descvr,
             &ilo_direct, &ihi_direct, direct_lscale, direct_rscale,
             &direct_abnrm, &direct_bbnrm, direct_rconde, direct_rcondv,
             direct_work, &lwork, direct_iwork, direct_bwork, &info_direct);
    pdggevx(&balanc, &jobvl, &jobvr, &sense, &n, alias_a, &ia, &ja, desca,
            alias_b, &ib, &jb, descb, alias_alphar, alias_alphai, alias_beta,
            alias_vl, &ilvl, &jvl, descvl, alias_vr, &ilvr, &jvr, descvr,
            &ilo_alias, &ihi_alias, alias_lscale, alias_rscale,
            &alias_abnrm, &alias_bbnrm, alias_rconde, alias_rcondv,
            alias_work, &lwork, alias_iwork, alias_bwork, &info_alias);

    ASSERT_EQ_INT(info_alias, info_direct, "pdggevx info");
    ASSERT_EQ_INT(ilo_alias, ilo_direct, "pdggevx ilo");
    ASSERT_EQ_INT(ihi_alias, ihi_direct, "pdggevx ihi");
    ASSERT_TRUE(compare_double_array_ieee(alias_a, direct_a, 1, 1.0e-12), "pdggevx a");
    ASSERT_TRUE(compare_double_array_ieee(alias_b, direct_b, 1, 1.0e-12), "pdggevx b");
    ASSERT_TRUE(compare_double_array_ieee(alias_alphar, direct_alphar, 1, 1.0e-12), "pdggevx alphar");
    ASSERT_TRUE(compare_double_array_ieee(alias_alphai, direct_alphai, 1, 1.0e-12), "pdggevx alphai");
    ASSERT_TRUE(compare_double_array_ieee(alias_beta, direct_beta, 1, 1.0e-12), "pdggevx beta");
    ASSERT_TRUE(compare_double_array_ieee(alias_lscale, direct_lscale, 1, 1.0e-12), "pdggevx lscale");
    ASSERT_TRUE(compare_double_array_ieee(alias_rscale, direct_rscale, 1, 1.0e-12), "pdggevx rscale");
    ASSERT_TRUE(compare_double_array_ieee(alias_rconde, direct_rconde, 1, 1.0e-12), "pdggevx rconde");
    ASSERT_TRUE(compare_double_array_ieee(alias_rcondv, direct_rcondv, 1, 1.0e-12), "pdggevx rcondv");
    ASSERT_TRUE(fabs(alias_abnrm - direct_abnrm) <= 1.0e-12, "pdggevx abnrm");
    ASSERT_TRUE(fabs(alias_bbnrm - direct_bbnrm) <= 1.0e-12, "pdggevx bbnrm");
}

int main(void) {
    TEST_SUITE("pdggevx_basic");
    test_pdggevx_matches_underscore_driver();
    print_test_summary("pdggevx_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}