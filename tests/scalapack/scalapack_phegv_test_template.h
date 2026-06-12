#ifndef SCALAPACK_PHEGV_FN
#error SCALAPACK_PHEGV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_DIRECT_FN
#error SCALAPACK_PHEGV_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_LABEL
#error SCALAPACK_PHEGV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_TYPE
#error SCALAPACK_PHEGV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_REAL_TYPE
#error SCALAPACK_PHEGV_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_VALUE
#error SCALAPACK_PHEGV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHEGV_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGV_ASSERT_REAL_EQ
#error SCALAPACK_PHEGV_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void phegv_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void phegv_assert_complex_array_eq(const SCALAPACK_PHEGV_TYPE *actual,
                                          const SCALAPACK_PHEGV_TYPE *expected,
                                          int count,
                                          const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGV_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void phegv_assert_real_array_eq(const SCALAPACK_PHEGV_REAL_TYPE *actual,
                                       const SCALAPACK_PHEGV_REAL_TYPE *expected,
                                       int count,
                                       const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGV_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_eigenvectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PHEGV_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEGV_LABEL ": eigenvector path matches direct call while offsets and descriptors are ignored");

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
        SCALAPACK_PHEGV_TYPE direct_a[4] = {
            SCALAPACK_PHEGV_VALUE(2.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEGV_TYPE direct_b[4] = {
            SCALAPACK_PHEGV_VALUE(1.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHEGV_TYPE wrapper_a[4];
        SCALAPACK_PHEGV_TYPE wrapper_b[4];
        SCALAPACK_PHEGV_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEGV_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGV_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGV_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_rwork[64] = {0};

        phegv_fill_desc(desca, 100);
        phegv_fill_desc(descb, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGV_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PHEGV_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGV_LABEL " eigenvectors info");
        phegv_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGV_LABEL " eigenvectors a");
        phegv_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGV_LABEL " eigenvectors b");
        phegv_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEGV_LABEL " eigenvectors w");
    }
}

static void test_eigenvalues_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PHEGV_LABEL ": eigenvalues-only path matches direct call");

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
        SCALAPACK_PHEGV_TYPE direct_a[4] = {
            SCALAPACK_PHEGV_VALUE(6.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEGV_TYPE direct_b[4] = {
            SCALAPACK_PHEGV_VALUE(2.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(1.0, 0.0),
        };
        SCALAPACK_PHEGV_TYPE wrapper_a[4];
        SCALAPACK_PHEGV_TYPE wrapper_b[4];
        SCALAPACK_PHEGV_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEGV_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGV_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGV_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_rwork[64] = {0};

        phegv_fill_desc(desca, 300);
        phegv_fill_desc(descb, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGV_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PHEGV_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGV_LABEL " eigenvalues info");
        phegv_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGV_LABEL " eigenvalues a");
        phegv_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGV_LABEL " eigenvalues b");
        phegv_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEGV_LABEL " eigenvalues w");
    }
}

static void test_invalid_uplo_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGV_LABEL ": invalid uplo matches direct error path");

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
        SCALAPACK_PHEGV_TYPE direct_a[4] = {
            SCALAPACK_PHEGV_VALUE(2.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEGV_TYPE direct_b[4] = {
            SCALAPACK_PHEGV_VALUE(1.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(0.0, 0.0),
            SCALAPACK_PHEGV_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHEGV_TYPE wrapper_a[4];
        SCALAPACK_PHEGV_TYPE wrapper_b[4];
        SCALAPACK_PHEGV_REAL_TYPE direct_w[2] = {11.0, 12.0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_w[2] = {11.0, 12.0};
        SCALAPACK_PHEGV_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGV_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGV_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_rwork[64] = {0};

        phegv_fill_desc(desca, 500);
        phegv_fill_desc(descb, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGV_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PHEGV_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGV_LABEL " invalid info");
        phegv_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGV_LABEL " invalid a");
        phegv_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGV_LABEL " invalid b");
        phegv_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEGV_LABEL " invalid w");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGV_LABEL ": singleton matrix matches direct call");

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
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int desca[9];
        int descb[9];
        SCALAPACK_PHEGV_TYPE direct_a[1] = {SCALAPACK_PHEGV_VALUE(4.0, 0.0)};
        SCALAPACK_PHEGV_TYPE direct_b[1] = {SCALAPACK_PHEGV_VALUE(2.0, 0.0)};
        SCALAPACK_PHEGV_TYPE wrapper_a[1];
        SCALAPACK_PHEGV_TYPE wrapper_b[1];
        SCALAPACK_PHEGV_REAL_TYPE direct_w[1] = {0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_w[1] = {0};
        SCALAPACK_PHEGV_TYPE direct_work[16] = {0};
        SCALAPACK_PHEGV_TYPE wrapper_work[16] = {0};
        SCALAPACK_PHEGV_REAL_TYPE direct_rwork[16] = {0};
        SCALAPACK_PHEGV_REAL_TYPE wrapper_rwork[16] = {0};

        phegv_fill_desc(desca, 700);
        phegv_fill_desc(descb, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGV_DIRECT_FN(&itype, &jobz, &uplo, &n, direct_a, &lda, direct_b, &ldb, direct_w,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PHEGV_FN(&itype, &jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_w, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGV_LABEL " singleton info");
        phegv_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHEGV_LABEL " singleton a");
        phegv_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PHEGV_LABEL " singleton b");
        phegv_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PHEGV_LABEL " singleton w");
    }
}

int main(void) {
    srand(42);
    test_eigenvectors_match_direct_and_ignore_offsets();
    test_eigenvalues_only_match_direct();
    test_invalid_uplo_matches_direct();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PHEGV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

/* End of scalapack_phegv_test_template.h */