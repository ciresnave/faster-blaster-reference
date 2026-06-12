#include "test_scalapack_wrapper_helpers.h"

#include <string.h>

extern void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                    float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja,
                     int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *z, int *iz, int *jz,
                     int *descz, float *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_pssygvd_matches_ssygvd(void) {
    TEST_CASE("pssygvd_ matches the underlying ssygvd_ driver");

    int itype = 1;
    char jobz = 'V';
    char uplo = 'L';
    int n = 3;
    int lda = 3;
    int ldb = 3;
    int lwork = 64;
    int liwork = 64;
    int info_direct = 0;
    int info_wrapper = 0;
    int ia = 3;
    int ja = 6;
    int ib = 9;
    int jb = 12;
    int iz = 15;
    int jz = 18;
    int desca[9];
    int descb[9];
    int descz[9];
    float direct_a[9] = {2.0f, 0.0f, 0.0f, 0.0f, 6.0f, 0.0f, 0.0f, 0.0f, 5.0f};
    float direct_b[9] = {1.0f, 0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f, 0.0f, 1.0f};
    float wrapper_a[9];
    float wrapper_b[9];
    float wrapper_z[9] = {0.0f};
    float direct_w[3] = {0.0f, 0.0f, 0.0f};
    float wrapper_w[3] = {0.0f, 0.0f, 0.0f};
    float direct_work[64] = {0.0f};
    float wrapper_work[64] = {0.0f};
    int direct_iwork[64] = {0};
    int wrapper_iwork[64] = {0};

    fill_desc(desca, 5300);
    fill_desc(descb, 5400);
    fill_desc(descz, 5500);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));
    memcpy(wrapper_b, direct_b, sizeof(direct_b));

    ssygvd_(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w, direct_work, &lwork, direct_iwork,
            &liwork, &info_direct);
    pssygvd_(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_w,
             wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, "pssygvd info");
    assert_f32_array_eq(wrapper_a, direct_a, 9, 1.0e-5f, "pssygvd a");
    assert_f32_array_eq(wrapper_b, direct_b, 9, 1.0e-5f, "pssygvd b");
    assert_f32_array_eq(wrapper_w, direct_w, 3, 1.0e-5f, "pssygvd w");
    assert_f32_array_eq(wrapper_z, direct_a, 9, 1.0e-5f, "pssygvd z");
}

int main(void) {
    TEST_SUITE("pssygvd basic");
    reset_test_stats();

    test_pssygvd_matches_ssygvd();

    print_test_summary("pssygvd basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}