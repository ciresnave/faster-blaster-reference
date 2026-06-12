#include "test_scalapack_wrapper_helpers.h"

#include <string.h>

extern void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                    float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);
extern void pssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia,
                     int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *vl, float *vu, int *il,
                     int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz,
                     int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr,
                     float *gap, int *info);

static void test_pssygvx_matches_ssygvx(void) {
    TEST_CASE("pssygvx_ matches the underlying ssygvx_ driver");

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
    float vl = 0.0f;
    float vu = 0.0f;
    int il = 1;
    int iu = 3;
    float abstol = 0.0f;
    float orfac = -1.0f;
    int ia = 3;
    int ja = 6;
    int ib = 9;
    int jb = 12;
    int iz = 15;
    int jz = 18;
    int desca[9];
    int descb[9];
    int descz[9];
    int direct_iwork[64] = {0};
    int wrapper_iwork[64] = {0};
    int direct_ifail[3] = {0};
    int wrapper_ifail[3] = {0};
    int iclustr[6] = {0};
    float gap[6] = {0.0f};
    float direct_a[9] = {2.0f, 0.0f, 0.0f, 0.0f, 6.0f, 0.0f, 0.0f, 0.0f, 5.0f};
    float direct_b[9] = {1.0f, 0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f, 0.0f, 1.0f};
    float wrapper_a[9];
    float wrapper_b[9];
    float direct_w[3] = {0.0f, 0.0f, 0.0f};
    float wrapper_w[3] = {0.0f, 0.0f, 0.0f};
    float direct_z[9] = {0.0f};
    float wrapper_z[9] = {0.0f};
    float direct_work[64] = {0.0f};
    float wrapper_work[64] = {0.0f};

    fill_desc(desca, 6500);
    fill_desc(descb, 6600);
    fill_desc(descz, 6700);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));
    memcpy(wrapper_b, direct_b, sizeof(direct_b));

    ssygvx_(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu, &il, &iu, &abstol,
            &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork, direct_ifail, &info_direct);
    pssygvx_(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &vl, &vu,
             &il, &iu, &abstol, &m_wrapper, &nz, wrapper_w, &orfac, wrapper_z, &iz, &jz, descz, wrapper_work,
             &lwork, wrapper_iwork, &liwork, wrapper_ifail, iclustr, gap, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, "pssygvx info");
    ASSERT_EQ_INT(m_wrapper, m_direct, "pssygvx m");
    assert_f32_array_eq(wrapper_a, direct_a, 9, 1.0e-5f, "pssygvx a");
    assert_f32_array_eq(wrapper_b, direct_b, 9, 1.0e-5f, "pssygvx b");
    assert_f32_array_eq(wrapper_w, direct_w, m_direct, 1.0e-5f, "pssygvx w");
    assert_f32_array_eq(wrapper_z, direct_z, 9, 1.0e-5f, "pssygvx z");
    assert_i32_array_eq(wrapper_ifail, direct_ifail, 3, "pssygvx ifail");
}

int main(void) {
    TEST_SUITE("pssygvx basic");
    reset_test_stats();

    test_pssygvx_matches_ssygvx();

    print_test_summary("pssygvx basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}