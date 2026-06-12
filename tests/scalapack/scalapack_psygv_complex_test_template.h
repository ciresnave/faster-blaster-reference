#ifndef SCALAPACK_PSYGV_COMPLEX_FN
#error SCALAPACK_PSYGV_COMPLEX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_DIRECT_FN
#error SCALAPACK_PSYGV_COMPLEX_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_LABEL
#error SCALAPACK_PSYGV_COMPLEX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_TYPE
#error SCALAPACK_PSYGV_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_REAL_TYPE
#error SCALAPACK_PSYGV_COMPLEX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_VALUE
#error SCALAPACK_PSYGV_COMPLEX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_ASSERT_EQ
#error SCALAPACK_PSYGV_COMPLEX_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGV_COMPLEX_ASSERT_REAL_EQ
#error SCALAPACK_PSYGV_COMPLEX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void psygv_complex_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void psygv_complex_assert_array_eq(const SCALAPACK_PSYGV_COMPLEX_TYPE *actual,
                                          const SCALAPACK_PSYGV_COMPLEX_TYPE *expected,
                                          int count,
                                          const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYGV_COMPLEX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void psygv_complex_assert_real_array_eq(const SCALAPACK_PSYGV_COMPLEX_REAL_TYPE *actual,
                                               const SCALAPACK_PSYGV_COMPLEX_REAL_TYPE *expected,
                                               int count,
                                               const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYGV_COMPLEX_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_eigenvectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYGV_COMPLEX_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYGV_COMPLEX_LABEL ": eigenvector path matches direct call while offsets and descriptors are ignored");

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_a[4] = {
            SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(5.0, 0.0)
        };
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_b[4] = {
            SCALAPACK_PSYGV_COMPLEX_VALUE(1.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0)
        };
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_a[4];
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_b[4];
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_work[64] = {0};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_work[64] = {0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_rwork[64] = {0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_rwork[64] = {0.0};

        psygv_complex_fill_desc(desca, 100);
        psygv_complex_fill_desc(descb, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGV_COMPLEX_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                          direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PSYGV_COMPLEX_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                                   descb, wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvectors info");
        psygv_complex_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvectors a");
        psygv_complex_assert_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvectors b");
        psygv_complex_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvectors w");
    }
}

static void test_eigenvalues_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PSYGV_COMPLEX_LABEL ": eigenvalues-only path matches direct call");

    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 25;
        int ja = 30;
        int ib = 35;
        int jb = 40;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_a[4] = {
            SCALAPACK_PSYGV_COMPLEX_VALUE(6.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(5.0, 0.0)
        };
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_b[4] = {
            SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(1.0, 0.0)
        };
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_a[4];
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_b[4];
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_work[64] = {0};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_work[64] = {0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_rwork[64] = {0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_rwork[64] = {0.0};

        psygv_complex_fill_desc(desca, 300);
        psygv_complex_fill_desc(descb, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGV_COMPLEX_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                          direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PSYGV_COMPLEX_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                                   descb, wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvalues info");
        psygv_complex_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvalues a");
        psygv_complex_assert_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvalues b");
        psygv_complex_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYGV_COMPLEX_LABEL " eigenvalues w");
    }
}

static void test_invalid_uplo_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYGV_COMPLEX_LABEL ": invalid uplo matches direct error path");

    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'X';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 45;
        int ja = 50;
        int ib = 55;
        int jb = 60;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_a[4] = {
            SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(5.0, 0.0)
        };
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_b[4] = {
            SCALAPACK_PSYGV_COMPLEX_VALUE(1.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0)
        };
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_a[4];
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_b[4];
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_w[2] = {11.0, 12.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_w[2] = {11.0, 12.0};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_work[64] = {0};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_work[64] = {0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_rwork[64] = {0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_rwork[64] = {0.0};

        psygv_complex_fill_desc(desca, 500);
        psygv_complex_fill_desc(descb, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGV_COMPLEX_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                          direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PSYGV_COMPLEX_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                                   descb, wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGV_COMPLEX_LABEL " invalid info");
        psygv_complex_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYGV_COMPLEX_LABEL " invalid a");
        psygv_complex_assert_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PSYGV_COMPLEX_LABEL " invalid b");
        psygv_complex_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYGV_COMPLEX_LABEL " invalid w");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYGV_COMPLEX_LABEL ": n=0 quick return matches direct call");

    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_a[1] = {SCALAPACK_PSYGV_COMPLEX_VALUE(4.0, 0.0)};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_b[1] = {SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0)};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_a[1];
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_b[1];
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_w[1] = {-1.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_w[1] = {-1.0};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_work[1] = {SCALAPACK_PSYGV_COMPLEX_VALUE(-2.0, 0.0)};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_work[1] = {SCALAPACK_PSYGV_COMPLEX_VALUE(-2.0, 0.0)};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_rwork[1] = {-3.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_rwork[1] = {-3.0};

        psygv_complex_fill_desc(desca, 700);
        psygv_complex_fill_desc(descb, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGV_COMPLEX_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                          direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PSYGV_COMPLEX_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                                   descb, wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGV_COMPLEX_LABEL " n-zero info");
        psygv_complex_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " n-zero a");
        psygv_complex_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " n-zero b");
        psygv_complex_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " n-zero w");
        psygv_complex_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " n-zero work");
        psygv_complex_assert_real_array_eq(wrapper_rwork, direct_rwork, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " n-zero rwork");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYGV_COMPLEX_LABEL ": singleton matrix matches direct call");

    {
        int itype = 3;
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 85;
        int ja = 90;
        int ib = 95;
        int jb = 100;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_a[1] = {SCALAPACK_PSYGV_COMPLEX_VALUE(4.0, 0.0)};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_b[1] = {SCALAPACK_PSYGV_COMPLEX_VALUE(2.0, 0.0)};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_a[1];
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_b[1];
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_w[1] = {0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_w[1] = {0.0};
        SCALAPACK_PSYGV_COMPLEX_TYPE direct_work[16] = {0};
        SCALAPACK_PSYGV_COMPLEX_TYPE wrapper_work[16] = {0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE direct_rwork[16] = {0.0};
        SCALAPACK_PSYGV_COMPLEX_REAL_TYPE wrapper_rwork[16] = {0.0};

        psygv_complex_fill_desc(desca, 900);
        psygv_complex_fill_desc(descb, 1000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGV_COMPLEX_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                          direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PSYGV_COMPLEX_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                                   descb, wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGV_COMPLEX_LABEL " singleton info");
        psygv_complex_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " singleton a");
        psygv_complex_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " singleton b");
        psygv_complex_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYGV_COMPLEX_LABEL " singleton w");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_eigenvectors_match_direct_and_ignore_offsets();
    test_eigenvalues_only_match_direct();
    test_invalid_uplo_matches_direct();
    test_zero_n_quick_return_matches_direct();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PSYGV_COMPLEX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}