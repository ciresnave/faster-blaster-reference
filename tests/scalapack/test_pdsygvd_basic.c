#include "test_scalapack_wrapper_helpers.h"

#include <string.h>

extern void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b,
                    int *ldb, double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pdsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja,
                     int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *z, int *iz, int *jz,
                     int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_pdsygvd_matches_dsygvd(void) {
    TEST_CASE("pdsygvd_ matches the underlying dsygvd_ driver");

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
    int ia = 2;
    int ja = 4;
    int ib = 6;
    int jb = 8;
    int iz = 10;
    int jz = 12;
    int desca[9];
    int descb[9];
    int descz[9];
    double direct_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
    double direct_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
    double wrapper_a[9];
    double wrapper_b[9];
    double wrapper_z[9] = {0.0};
    double direct_w[3] = {0.0, 0.0, 0.0};
    double wrapper_w[3] = {0.0, 0.0, 0.0};
    double direct_work[64] = {0.0};
    double wrapper_work[64] = {0.0};
    int direct_iwork[64] = {0};
    int wrapper_iwork[64] = {0};

    fill_desc(desca, 5600);
    fill_desc(descb, 5700);
    fill_desc(descz, 5800);
    memcpy(wrapper_a, direct_a, sizeof(direct_a));
    memcpy(wrapper_b, direct_b, sizeof(direct_b));

    dsygvd_(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w, direct_work, &lwork, direct_iwork,
            &liwork, &info_direct);
    pdsygvd_(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, wrapper_w,
             wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

    ASSERT_EQ_INT(info_wrapper, info_direct, "pdsygvd info");
    assert_f64_array_eq(wrapper_a, direct_a, 9, 1.0e-12, "pdsygvd a");
    assert_f64_array_eq(wrapper_b, direct_b, 9, 1.0e-12, "pdsygvd b");
    assert_f64_array_eq(wrapper_w, direct_w, 3, 1.0e-12, "pdsygvd w");
    assert_f64_array_eq(wrapper_z, direct_a, 9, 1.0e-12, "pdsygvd z");
}

int main(void) {
    TEST_SUITE("pdsygvd basic");
    reset_test_stats();

    test_pdsygvd_matches_dsygvd();

    print_test_summary("pdsygvd basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}