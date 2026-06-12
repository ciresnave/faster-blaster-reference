/* Test for spoevx_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spoevx_(const char *jobz, const char *range, const char *uplo, int *n, float *ap, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *lwork,
                    int *iwork, int *ifail, int *info);

static void test_spoevx_rejects_negative_n(void) {
    char jobz = 'N';
    char range = 'A';
    char uplo = 'U';
    int n = -1;
    float ap[1] = {3.0f};
    float vl = 0.0f;
    float vu = 0.0f;
    int il = 1;
    int iu = 1;
    float abstol = 0.0f;
    int m = -1;
    float w[1] = {9.0f};
    float z[1] = {5.0f};
    int ldz = 1;
    float work[1] = {7.0f};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = 0;

    spoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, -4, "spoevx_ negative n info");
}

static void test_spoevx_rejects_small_ldz(void) {
    char jobz = 'N';
    char range = 'A';
    char uplo = 'L';
    int n = 2;
    float ap[4] = {
        1.0f,
        0.0f,
        0.0f,
        2.0f,
    };
    float vl = 0.0f;
    float vu = 0.0f;
    int il = 1;
    int iu = 2;
    float abstol = 0.0f;
    int m = -1;
    float w[2] = {9.0f, 8.0f};
    float z[2] = {7.0f, 6.0f};
    int ldz = 1;
    float work[1] = {5.0f};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = 0;

    spoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, -10, "spoevx_ short ldz info");
}

static void test_spoevx_zero_size_preserves_outputs(void) {
    char jobz = 'V';
    char range = 'A';
    char uplo = 'U';
    int n = 0;
    float ap[1] = {3.0f};
    float vl = -1.0f;
    float vu = 1.0f;
    int il = 1;
    int iu = 1;
    float abstol = 0.25f;
    int m = 99;
    float w[2] = {4.0f, 5.0f};
    float z[2] = {6.0f, 7.0f};
    int ldz = 0;
    float work[1] = {8.0f};
    int lwork = 1;
    int iwork = 123;
    int ifail = 456;
    int info = -1;

    spoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "spoevx_ zero-size info");
    ASSERT_EQ_INT(m, 0, "spoevx_ zero-size m");
    ASSERT_EQ_FLT(w[0], 4.0f, 0.0f, "spoevx_ zero-size preserves w[0]");
    ASSERT_EQ_FLT(w[1], 5.0f, 0.0f, "spoevx_ zero-size preserves w[1]");
    ASSERT_EQ_FLT(z[0], 6.0f, 0.0f, "spoevx_ zero-size preserves z[0]");
    ASSERT_EQ_FLT(z[1], 7.0f, 0.0f, "spoevx_ zero-size preserves z[1]");
}

static void test_spoevx_range_all_copies_dense_diagonal(void) {
    char jobz = 'V';
    char range = 'A';
    char uplo = 'L';
    int n = 3;
    float ap[9] = {
        4.0f, 9.0f, 8.0f, 7.0f, 2.5f, 6.0f, 5.0f, 4.0f, -1.5f,
    };
    float vl = -10.0f;
    float vu = 10.0f;
    int il = 1;
    int iu = 3;
    float abstol = 0.0f;
    int m = -1;
    float w[4] = {99.0f, 98.0f, 97.0f, 96.0f};
    float z[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    int ldz = 3;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = -1;

    spoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "spoevx_ range A info");
    ASSERT_EQ_INT(m, 3, "spoevx_ range A m");
    ASSERT_EQ_FLT(w[0], 4.0f, 0.0f, "spoevx_ range A w[0]");
    ASSERT_EQ_FLT(w[1], 2.5f, 0.0f, "spoevx_ range A w[1]");
    ASSERT_EQ_FLT(w[2], -1.5f, 0.0f, "spoevx_ range A w[2]");
    ASSERT_EQ_FLT(w[3], 96.0f, 0.0f, "spoevx_ range A preserves tail");
    ASSERT_EQ_FLT(z[0], 1.0f, 0.0f, "spoevx_ range A preserves z[0]");
    ASSERT_EQ_FLT(z[1], 2.0f, 0.0f, "spoevx_ range A preserves z[1]");
    ASSERT_EQ_FLT(z[2], 3.0f, 0.0f, "spoevx_ range A preserves z[2]");
    ASSERT_EQ_FLT(z[3], 4.0f, 0.0f, "spoevx_ range A preserves z[3]");
}

static void test_spoevx_value_range_filters_inclusively(void) {
    char jobz = 'N';
    char range = 'V';
    char uplo = 'U';
    int n = 4;
    float ap[16] = {
        -2.0f, 0.0f, 0.0f, 0.0f, 1.0f, 1.5f, 0.0f, 0.0f, 2.0f, 3.0f, 3.0f, 0.0f, 4.0f, 5.0f, 6.0f, 4.5f,
    };
    float vl = 1.5f;
    float vu = 3.0f;
    int il = 1;
    int iu = 4;
    float abstol = 0.0f;
    int m = -1;
    float w[4] = {9.0f, 8.0f, 7.0f, 6.0f};
    float z[1] = {5.0f};
    int ldz = 4;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = -1;

    spoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "spoevx_ range V info");
    ASSERT_EQ_INT(m, 2, "spoevx_ range V m");
    ASSERT_EQ_FLT(w[0], 1.5f, 0.0f, "spoevx_ range V w[0]");
    ASSERT_EQ_FLT(w[1], 3.0f, 0.0f, "spoevx_ range V w[1]");
    ASSERT_EQ_FLT(w[2], 7.0f, 0.0f, "spoevx_ range V preserves tail[0]");
    ASSERT_EQ_FLT(w[3], 6.0f, 0.0f, "spoevx_ range V preserves tail[1]");
}

static void test_spoevx_index_range_uses_one_based_bounds(void) {
    char jobz = 'N';
    char range = 'I';
    char uplo = 'U';
    int n = 4;
    float ap[16] = {
        8.0f, 0.0f, 0.0f, 0.0f, 1.0f, 6.0f, 0.0f, 0.0f, 2.0f, 3.0f, 4.0f, 0.0f, 5.0f, 6.0f, 7.0f, 2.0f,
    };
    float vl = 0.0f;
    float vu = 0.0f;
    int il = 2;
    int iu = 3;
    float abstol = 0.0f;
    int m = -1;
    float w[4] = {9.0f, 8.0f, 7.0f, 6.0f};
    float z[1] = {5.0f};
    int ldz = 4;
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = -1;

    spoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "spoevx_ range I info");
    ASSERT_EQ_INT(m, 2, "spoevx_ range I m");
    ASSERT_EQ_FLT(w[0], 6.0f, 0.0f, "spoevx_ range I w[0]");
    ASSERT_EQ_FLT(w[1], 4.0f, 0.0f, "spoevx_ range I w[1]");
    ASSERT_EQ_FLT(w[2], 7.0f, 0.0f, "spoevx_ range I preserves tail[0]");
    ASSERT_EQ_FLT(w[3], 6.0f, 0.0f, "spoevx_ range I preserves tail[1]");
}

static void test_spoevx_basic(void) {
    TEST_SUITE("spoevx_ basic");

    TEST_CASE("rejects negative n");
    test_spoevx_rejects_negative_n();

    TEST_CASE("rejects ldz smaller than n");
    test_spoevx_rejects_small_ldz();

    TEST_CASE("zero size preserves outputs");
    test_spoevx_zero_size_preserves_outputs();

    TEST_CASE("range A copies dense diagonal");
    test_spoevx_range_all_copies_dense_diagonal();

    TEST_CASE("range V filters diagonal inclusively");
    test_spoevx_value_range_filters_inclusively();

    TEST_CASE("range I uses one-based inclusive indices");
    test_spoevx_index_range_uses_one_based_bounds();
}

int main(void) {
    srand(42);
    test_spoevx_basic();
    print_test_summary("spoevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
