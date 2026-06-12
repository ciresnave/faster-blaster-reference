#include "test_scalapack_wrapper_helpers.h"

#include <string.h>

extern void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                    double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);
extern void pdsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia,
                     int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *vl, double *vu, int *il,
                     int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz,
                     int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail,
                     int *iclustr, double *gap, int *info);

static void test_pdsygvx_matches_dsygvx(void) {
    TEST_CASE("pdsygvx_ matches the underlying dsygvx_ driver");

    int itype = 1;
    char jobz = 'V';
    char range = 'A';
    char uplo = 'L';
    int n = 3;
    int lda = 3;
    int ldb = 3;
    int ldz = 3;
    int lwork = 64;
    int liwork = 64;
    int info_direct = 0;
    int info_wrapper = 0;
    int m_direct = 0;
    int m_wrapper = 0;
    int nz = 0;
    double vl = 0.0;
    double vu = 0.0;
    int il = 1;
    int iu = 3;
    double abstol = 0.0;
    double orfac = -1.0;
    int ia = 2;
    int ja = 4;
    int ib = 6;
    int jb = 8;
    int iz = 10;
    int jz = 12;
    int desca[9];
    int descb[9];
    int descz[9];
    int direct_iwork[64] = {0};
    int wrapper_iwork[64] = {0};
    int direct_ifail[3] = {0};
    int wrapper_ifail[3] = {0};
    int iclustr[6] = {0};
    double gap[6] = {0.0};
    double direct_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
    double direct_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
    double wrapper_a[9];
    double wrapper_b[9];
    double direct_w[3] = {0.0, 0.0, 0.0};
    double wrapper_w[3] = {0.0, 0.0, 0.0};
    double direct_z[9] = {0.0};
    double wrapper_z[9] = {0.0};
    double direct_work[64] = {0.0};
    double wrapper_work[64] = {0.0};

    fill_desc(desca, 6800);
    fill_desc(descb, 6900);
    fill_desc(descz, 7000);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));
    memcpy(wrapper_b, direct_b, sizeof(direct_b));

    dsygvx_(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu, &il, &iu, &abstol,
            &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork, direct_ifail, &info_direct);
    pdsygvx_(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &vl, &vu,
             &il, &iu, &abstol, &m_wrapper, &nz, wrapper_w, &orfac, wrapper_z, &iz, &jz, descz, wrapper_work,
             &lwork, wrapper_iwork, &liwork, wrapper_ifail, iclustr, gap, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, "pdsygvx info");
    ASSERT_EQ_INT(m_wrapper, m_direct, "pdsygvx m");
    assert_f64_array_eq(wrapper_a, direct_a, 9, 1.0e-12, "pdsygvx a");
    assert_f64_array_eq(wrapper_b, direct_b, 9, 1.0e-12, "pdsygvx b");
    assert_f64_array_eq(wrapper_w, direct_w, m_direct, 1.0e-12, "pdsygvx w");
    assert_f64_array_eq(wrapper_z, direct_z, 9, 1.0e-12, "pdsygvx z");
    assert_i32_array_eq(wrapper_ifail, direct_ifail, 3, "pdsygvx ifail");
}

int main(void) {
    TEST_SUITE("pdsygvx basic");
    reset_test_stats();

    test_pdsygvx_matches_dsygvx();

    print_test_summary("pdsygvx basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}