#ifndef SCALAPACK_PSYEVD_FN
#error SCALAPACK_PSYEVD_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVD_DIRECT_FN
#error SCALAPACK_PSYEVD_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVD_LABEL
#error SCALAPACK_PSYEVD_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVD_REAL_TYPE
#error SCALAPACK_PSYEVD_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVD_ASSERT_EQ
#error SCALAPACK_PSYEVD_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void psyevd_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void psyevd_assert_real_array_eq(const SCALAPACK_PSYEVD_REAL_TYPE *actual,
                                        const SCALAPACK_PSYEVD_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYEVD_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void psyevd_assert_int_array_eq(const int *actual, const int *expected, int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_INT(actual[index], expected[index], label);
    }
}

static void test_vector_path_matches_direct_and_leaves_z_unchanged(void) {
    TEST_SUITE(SCALAPACK_PSYEVD_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYEVD_LABEL ": vector path matches direct driver while leaving z untouched");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 16;
        int liwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int iz = 15;
        int jz = 20;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEVD_REAL_TYPE direct_a[4] = {2.0, 0.0, 0.0, 5.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEVD_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVD_REAL_TYPE expected_z[4] = {-1.0, -2.0, -3.0, -4.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_z[4];
        SCALAPACK_PSYEVD_REAL_TYPE direct_work[16] = {0.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_work[16] = {0.0};
        int direct_iwork[16] = {0};
        int wrapper_iwork[16] = {0};

        psyevd_fill_desc(desca, 100);
        psyevd_fill_desc(descz, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PSYEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_iwork,
                                   &liwork, &info_direct);
        SCALAPACK_PSYEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVD_LABEL " vectors info");
        psyevd_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEVD_LABEL " vectors a");
        psyevd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYEVD_LABEL " vectors w");
        psyevd_assert_real_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PSYEVD_LABEL " vectors z");
        psyevd_assert_int_array_eq(wrapper_iwork, direct_iwork, 16, SCALAPACK_PSYEVD_LABEL " vectors iwork");
    }
}

static void test_eigenvalues_only_match_direct_and_leave_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYEVD_LABEL ": eigenvalues-only path matches direct driver and leaves z untouched");

    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 16;
        int liwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 25;
        int ja = 30;
        int iz = 35;
        int jz = 40;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEVD_REAL_TYPE direct_a[4] = {3.0, 0.0, 0.0, 8.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEVD_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVD_REAL_TYPE expected_z[4] = {9.0, 8.0, 7.0, 6.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_z[4];
        SCALAPACK_PSYEVD_REAL_TYPE direct_work[16] = {0.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_work[16] = {0.0};
        int direct_iwork[16] = {0};
        int wrapper_iwork[16] = {0};

        psyevd_fill_desc(desca, 300);
        psyevd_fill_desc(descz, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PSYEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_iwork,
                                   &liwork, &info_direct);
        SCALAPACK_PSYEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVD_LABEL " values info");
        psyevd_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEVD_LABEL " values a");
        psyevd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYEVD_LABEL " values w");
        psyevd_assert_real_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PSYEVD_LABEL " values z");
    }
}

static void test_workspace_query_matches_direct_and_leaves_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYEVD_LABEL ": workspace query matches direct driver and leaves z untouched");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int liwork = -1;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 45;
        int ja = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEVD_REAL_TYPE direct_a[4] = {2.0, 0.0, 0.0, 5.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEVD_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVD_REAL_TYPE expected_z[4] = {1.0, 2.0, 3.0, 4.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_z[4];
        SCALAPACK_PSYEVD_REAL_TYPE direct_work[1] = {0.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_work[1] = {0.0};
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};

        psyevd_fill_desc(desca, 500);
        psyevd_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PSYEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_iwork,
                                   &liwork, &info_direct);
        SCALAPACK_PSYEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVD_LABEL " query info");
        psyevd_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEVD_LABEL " query a");
        psyevd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PSYEVD_LABEL " query w");
        psyevd_assert_real_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PSYEVD_LABEL " query z");
        psyevd_assert_real_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYEVD_LABEL " query work");
        psyevd_assert_int_array_eq(wrapper_iwork, direct_iwork, 1, SCALAPACK_PSYEVD_LABEL " query iwork");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYEVD_LABEL ": n=0 quick return matches direct driver");

    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int liwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        int ia = 65;
        int ja = 70;
        int iz = 75;
        int jz = 80;
        int desca[9];
        int descz[9];
        SCALAPACK_PSYEVD_REAL_TYPE direct_a[1] = {4.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_a[1];
        SCALAPACK_PSYEVD_REAL_TYPE direct_w[1] = {-1.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_w[1] = {-1.0};
        SCALAPACK_PSYEVD_REAL_TYPE expected_z[1] = {-2.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_z[1];
        SCALAPACK_PSYEVD_REAL_TYPE direct_work[1] = {-3.0};
        SCALAPACK_PSYEVD_REAL_TYPE wrapper_work[1] = {-3.0};
        int direct_iwork[1] = {-4};
        int wrapper_iwork[1] = {-4};

        psyevd_fill_desc(desca, 700);
        psyevd_fill_desc(descz, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PSYEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_iwork,
                                   &liwork, &info_direct);
        SCALAPACK_PSYEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVD_LABEL " n-zero info");
        psyevd_assert_real_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYEVD_LABEL " n-zero a");
        psyevd_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYEVD_LABEL " n-zero w");
        psyevd_assert_real_array_eq(wrapper_z, expected_z, 1, SCALAPACK_PSYEVD_LABEL " n-zero z");
        psyevd_assert_real_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYEVD_LABEL " n-zero work");
        psyevd_assert_int_array_eq(wrapper_iwork, direct_iwork, 1, SCALAPACK_PSYEVD_LABEL " n-zero iwork");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_vector_path_matches_direct_and_leaves_z_unchanged();
    test_eigenvalues_only_match_direct_and_leave_z_unchanged();
    test_workspace_query_matches_direct_and_leaves_z_unchanged();
    test_zero_n_quick_return_matches_direct();
    print_test_summary(SCALAPACK_PSYEVD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}