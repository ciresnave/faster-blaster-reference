#ifndef SCALAPACK_PSYEV_FN
#error SCALAPACK_PSYEV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEV_DIRECT_FN
#error SCALAPACK_PSYEV_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEV_LABEL
#error SCALAPACK_PSYEV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEV_REAL_TYPE
#error SCALAPACK_PSYEV_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEV_ASSERT_EQ
#error SCALAPACK_PSYEV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void psyev_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void psyev_assert_real_array_eq(const SCALAPACK_PSYEV_REAL_TYPE *actual,
                                       const SCALAPACK_PSYEV_REAL_TYPE *expected,
                                       int count,
                                       const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYEV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_eigenvectors_match_direct_and_copy_into_z(void) {
    TEST_SUITE(SCALAPACK_PSYEV_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYEV_LABEL ": eigenvector path matches direct driver and copies eigenvectors into z");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int iz = 15;
        int jz = 20;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEV_REAL_TYPE direct_a[4] = {2.0, 0.0, 0.0, 5.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEV_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_z[4] = {-1.0, -2.0, -3.0, -4.0};
        SCALAPACK_PSYEV_REAL_TYPE direct_work[16] = {0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_work[16] = {0.0};

        psyev_fill_desc(desca, 100);
        psyev_fill_desc(descz, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PSYEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, &info_direct);
        SCALAPACK_PSYEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEV_LABEL " vectors info");
        psyev_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEV_LABEL " vectors a");
        psyev_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYEV_LABEL " vectors w");
        psyev_assert_real_array_eq(wrapper_z, direct_a, 4, SCALAPACK_PSYEV_LABEL " vectors z");
    }
}

static void test_eigenvalues_only_match_direct_and_leave_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYEV_LABEL ": eigenvalues-only path matches direct driver and leaves z unchanged");

    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 25;
        int ja = 30;
        int iz = 35;
        int jz = 40;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEV_REAL_TYPE direct_a[4] = {3.0, 0.0, 0.0, 8.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEV_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEV_REAL_TYPE expected_z[4] = {9.0, 8.0, 7.0, 6.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_z[4];
        SCALAPACK_PSYEV_REAL_TYPE direct_work[16] = {0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_work[16] = {0.0};

        psyev_fill_desc(desca, 300);
        psyev_fill_desc(descz, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PSYEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, &info_direct);
        SCALAPACK_PSYEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEV_LABEL " values info");
        psyev_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEV_LABEL " values a");
        psyev_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYEV_LABEL " values w");
        psyev_assert_real_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PSYEV_LABEL " values z");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYEV_LABEL ": n=0 quick return matches direct driver");

    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        int ia = 45;
        int ja = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEV_REAL_TYPE direct_a[1] = {4.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_a[1];
        SCALAPACK_PSYEV_REAL_TYPE direct_w[1] = {-1.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_w[1] = {-1.0};
        SCALAPACK_PSYEV_REAL_TYPE expected_z[1] = {-2.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_z[1];
        SCALAPACK_PSYEV_REAL_TYPE direct_work[1] = {-3.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_work[1] = {-3.0};

        psyev_fill_desc(desca, 500);
        psyev_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PSYEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, &info_direct);
        SCALAPACK_PSYEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEV_LABEL " n-zero info");
        psyev_assert_real_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYEV_LABEL " n-zero a");
        psyev_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYEV_LABEL " n-zero w");
        psyev_assert_real_array_eq(wrapper_z, expected_z, 1, SCALAPACK_PSYEV_LABEL " n-zero z");
        psyev_assert_real_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYEV_LABEL " n-zero work");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYEV_LABEL ": singleton path matches direct driver");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 65;
        int ja = 70;
        int iz = 75;
        int jz = 80;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEV_REAL_TYPE direct_a[1] = {4.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_a[1];
        SCALAPACK_PSYEV_REAL_TYPE direct_w[1] = {0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_w[1] = {0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_z[1] = {-5.0};
        SCALAPACK_PSYEV_REAL_TYPE direct_work[8] = {0.0};
        SCALAPACK_PSYEV_REAL_TYPE wrapper_work[8] = {0.0};

        psyev_fill_desc(desca, 700);
        psyev_fill_desc(descz, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PSYEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, &info_direct);
        SCALAPACK_PSYEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEV_LABEL " singleton info");
        psyev_assert_real_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYEV_LABEL " singleton a");
        psyev_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYEV_LABEL " singleton w");
        psyev_assert_real_array_eq(wrapper_z, direct_a, 1, SCALAPACK_PSYEV_LABEL " singleton z");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_eigenvectors_match_direct_and_copy_into_z();
    test_eigenvalues_only_match_direct_and_leave_z_unchanged();
    test_zero_n_quick_return_matches_direct();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PSYEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}