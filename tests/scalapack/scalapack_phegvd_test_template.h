#ifndef SCALAPACK_PHEGVD_FN
#error SCALAPACK_PHEGVD_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_DIRECT_FN
#error SCALAPACK_PHEGVD_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_LABEL
#error SCALAPACK_PHEGVD_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_TYPE
#error SCALAPACK_PHEGVD_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_REAL_TYPE
#error SCALAPACK_PHEGVD_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_VALUE
#error SCALAPACK_PHEGVD_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHEGVD_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVD_ASSERT_REAL_EQ
#error SCALAPACK_PHEGVD_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void phegvd_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void phegvd_assert_complex_array_eq(const SCALAPACK_PHEGVD_TYPE *actual,
                                           const SCALAPACK_PHEGVD_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGVD_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void phegvd_assert_real_array_eq(const SCALAPACK_PHEGVD_REAL_TYPE *actual,
                                        const SCALAPACK_PHEGVD_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGVD_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_eigenvectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PHEGVD_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEGVD_LABEL ": eigenvector path matches direct call while offsets and descriptors are ignored");

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int iz = 25;
        int jz = 30;
        int desca[9];
        int descb[9];
        int descz[9];
        SCALAPACK_PHEGVD_TYPE direct_a[4] = {
            SCALAPACK_PHEGVD_VALUE(2.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEGVD_TYPE direct_b[4] = {
            SCALAPACK_PHEGVD_VALUE(1.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHEGVD_TYPE wrapper_a[4];
        SCALAPACK_PHEGVD_TYPE wrapper_b[4];
        SCALAPACK_PHEGVD_TYPE wrapper_z[4] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE direct_w[2] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHEGVD_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGVD_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE wrapper_rwork[64] = {0};
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};

        phegvd_fill_desc(desca, 100);
        phegvd_fill_desc(descb, 200);
        phegvd_fill_desc(descz, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGVD_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                   direct_work, &lwork, direct_rwork, &lrwork, direct_iwork, &liwork,
                                   &info_direct);
        SCALAPACK_PHEGVD_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                            wrapper_w, wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_rwork,
                            &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGVD_LABEL " eigenvectors info");
        phegvd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGVD_LABEL " eigenvectors a");
        phegvd_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGVD_LABEL " eigenvectors b");
        phegvd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEGVD_LABEL " eigenvectors w");
        phegvd_assert_complex_array_eq(wrapper_z, direct_a, 4, SCALAPACK_PHEGVD_LABEL " eigenvectors z");
    }
}

static void test_eigenvalues_only_match_direct_and_leave_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PHEGVD_LABEL ": eigenvalues-only path matches direct call and leaves z unchanged");

    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 35;
        int ja = 40;
        int ib = 45;
        int jb = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descb[9];
        int descz[9];
        SCALAPACK_PHEGVD_TYPE direct_a[4] = {
            SCALAPACK_PHEGVD_VALUE(6.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(3.0, 0.0),
        };
        SCALAPACK_PHEGVD_TYPE direct_b[4] = {
            SCALAPACK_PHEGVD_VALUE(2.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVD_VALUE(1.0, 0.0),
        };
        SCALAPACK_PHEGVD_TYPE wrapper_a[4];
        SCALAPACK_PHEGVD_TYPE wrapper_b[4];
        SCALAPACK_PHEGVD_TYPE expected_z[4] = {
            SCALAPACK_PHEGVD_VALUE(9.0, 1.0),
            SCALAPACK_PHEGVD_VALUE(8.0, 2.0),
            SCALAPACK_PHEGVD_VALUE(7.0, 3.0),
            SCALAPACK_PHEGVD_VALUE(6.0, 4.0),
        };
        SCALAPACK_PHEGVD_TYPE wrapper_z[4];
        SCALAPACK_PHEGVD_REAL_TYPE direct_w[2] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHEGVD_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGVD_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE wrapper_rwork[64] = {0};
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};

        phegvd_fill_desc(desca, 400);
        phegvd_fill_desc(descb, 500);
        phegvd_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PHEGVD_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                   direct_work, &lwork, direct_rwork, &lrwork, direct_iwork, &liwork,
                                   &info_direct);
        SCALAPACK_PHEGVD_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                            wrapper_w, wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_rwork,
                            &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGVD_LABEL " eigenvalues only info");
        phegvd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGVD_LABEL " eigenvalues only a");
        phegvd_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGVD_LABEL " eigenvalues only b");
        phegvd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEGVD_LABEL " eigenvalues only w");
        phegvd_assert_complex_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PHEGVD_LABEL " eigenvalues only z");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGVD_LABEL ": singleton matrix matches direct call");

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 16;
        int lrwork = 16;
        int liwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int iz = 85;
        int jz = 90;
        int desca[9];
        int descb[9];
        int descz[9];
        SCALAPACK_PHEGVD_TYPE direct_a[1] = {SCALAPACK_PHEGVD_VALUE(4.0, 0.0)};
        SCALAPACK_PHEGVD_TYPE direct_b[1] = {SCALAPACK_PHEGVD_VALUE(2.0, 0.0)};
        SCALAPACK_PHEGVD_TYPE wrapper_a[1];
        SCALAPACK_PHEGVD_TYPE wrapper_b[1];
        SCALAPACK_PHEGVD_TYPE wrapper_z[1] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE direct_w[1] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE wrapper_w[1] = {0};
        SCALAPACK_PHEGVD_TYPE direct_work[16] = {0};
        SCALAPACK_PHEGVD_TYPE wrapper_work[16] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE direct_rwork[16] = {0};
        SCALAPACK_PHEGVD_REAL_TYPE wrapper_rwork[16] = {0};
        int direct_iwork[8] = {0};
        int wrapper_iwork[8] = {0};

        phegvd_fill_desc(desca, 700);
        phegvd_fill_desc(descb, 800);
        phegvd_fill_desc(descz, 900);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGVD_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                   direct_work, &lwork, direct_rwork, &lrwork, direct_iwork, &liwork,
                                   &info_direct);
        SCALAPACK_PHEGVD_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                            wrapper_w, wrapper_z, &iz, &jz, descz, wrapper_work, &lwork, wrapper_rwork,
                            &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGVD_LABEL " singleton info");
        phegvd_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHEGVD_LABEL " singleton a");
        phegvd_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PHEGVD_LABEL " singleton b");
        phegvd_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PHEGVD_LABEL " singleton w");
        phegvd_assert_complex_array_eq(wrapper_z, direct_a, 1, SCALAPACK_PHEGVD_LABEL " singleton z");
    }
}

int main(void) {
    reset_test_stats();
    test_eigenvectors_match_direct_and_ignore_offsets();
    test_eigenvalues_only_match_direct_and_leave_z_unchanged();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PHEGVD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}