/* Test for dpoevx_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpoevx_(const char *jobz, const char *range, const char *uplo, int *n, double *ap, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *lwork,
                    int *iwork, int *ifail, int *info);

static void test_dpoevx_rejects_negative_n(void) {
    char jobz = 'N';
    char range = 'A';
    char uplo = 'U';
    int n = -1;
    double ap[1] = {3.0};
    double vl = 0.0;
    double vu = 0.0;
    int il = 1;
    int iu = 1;
    double abstol = 0.0;
    int m = -1;
    double w[1] = {9.0};
    double z[1] = {5.0};
    int ldz = 1;
    double work[1] = {7.0};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = 0;

    dpoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, -4, "dpoevx_ negative n info");
}

static void test_dpoevx_rejects_small_ldz(void) {
    char jobz = 'N';
    char range = 'A';
    char uplo = 'L';
    int n = 2;
    double ap[4] = {
        1.0,
        0.0,
        0.0,
        2.0,
    };
    double vl = 0.0;
    double vu = 0.0;
    int il = 1;
    int iu = 2;
    double abstol = 0.0;
    int m = -1;
    double w[2] = {9.0, 8.0};
    double z[2] = {7.0, 6.0};
    int ldz = 1;
    double work[1] = {5.0};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = 0;

    dpoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, -10, "dpoevx_ short ldz info");
}

static void test_dpoevx_zero_size_preserves_outputs(void) {
    char jobz = 'V';
    char range = 'A';
    char uplo = 'U';
    int n = 0;
    double ap[1] = {3.0};
    double vl = -1.0;
    double vu = 1.0;
    int il = 1;
    int iu = 1;
    double abstol = 0.25;
    int m = 99;
    double w[2] = {4.0, 5.0};
    double z[2] = {6.0, 7.0};
    int ldz = 0;
    double work[1] = {8.0};
    int lwork = 1;
    int iwork = 123;
    int ifail = 456;
    int info = -1;

    dpoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "dpoevx_ zero-size info");
    ASSERT_EQ_INT(m, 0, "dpoevx_ zero-size m");
    ASSERT_EQ_DBL(w[0], 4.0, 0.0, "dpoevx_ zero-size preserves w[0]");
    ASSERT_EQ_DBL(w[1], 5.0, 0.0, "dpoevx_ zero-size preserves w[1]");
    ASSERT_EQ_DBL(z[0], 6.0, 0.0, "dpoevx_ zero-size preserves z[0]");
    ASSERT_EQ_DBL(z[1], 7.0, 0.0, "dpoevx_ zero-size preserves z[1]");
}

static void test_dpoevx_range_all_copies_dense_diagonal(void) {
    char jobz = 'V';
    char range = 'A';
    char uplo = 'L';
    int n = 3;
    double ap[9] = {
        4.0, 9.0, 8.0, 7.0, 2.5, 6.0, 5.0, 4.0, -1.5,
    };
    double vl = -10.0;
    double vu = 10.0;
    int il = 1;
    int iu = 3;
    double abstol = 0.0;
    int m = -1;
    double w[4] = {99.0, 98.0, 97.0, 96.0};
    double z[4] = {1.0, 2.0, 3.0, 4.0};
    int ldz = 3;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = -1;

    dpoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "dpoevx_ range A info");
    ASSERT_EQ_INT(m, 3, "dpoevx_ range A m");
    ASSERT_EQ_DBL(w[0], 4.0, 0.0, "dpoevx_ range A w[0]");
    ASSERT_EQ_DBL(w[1], 2.5, 0.0, "dpoevx_ range A w[1]");
    ASSERT_EQ_DBL(w[2], -1.5, 0.0, "dpoevx_ range A w[2]");
    ASSERT_EQ_DBL(w[3], 96.0, 0.0, "dpoevx_ range A preserves tail");
    ASSERT_EQ_DBL(z[0], 1.0, 0.0, "dpoevx_ range A preserves z[0]");
    ASSERT_EQ_DBL(z[1], 2.0, 0.0, "dpoevx_ range A preserves z[1]");
    ASSERT_EQ_DBL(z[2], 3.0, 0.0, "dpoevx_ range A preserves z[2]");
    ASSERT_EQ_DBL(z[3], 4.0, 0.0, "dpoevx_ range A preserves z[3]");
}

static void test_dpoevx_value_range_filters_inclusively(void) {
    char jobz = 'N';
    char range = 'V';
    char uplo = 'U';
    int n = 4;
    double ap[16] = {
        -2.0, 0.0, 0.0, 0.0, 1.0, 1.5, 0.0, 0.0, 2.0, 3.0, 3.0, 0.0, 4.0, 5.0, 6.0, 4.5,
    };
    double vl = 1.5;
    double vu = 3.0;
    int il = 1;
    int iu = 4;
    double abstol = 0.0;
    int m = -1;
    double w[4] = {9.0, 8.0, 7.0, 6.0};
    double z[1] = {5.0};
    int ldz = 4;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = -1;

    dpoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "dpoevx_ range V info");
    ASSERT_EQ_INT(m, 2, "dpoevx_ range V m");
    ASSERT_EQ_DBL(w[0], 1.5, 0.0, "dpoevx_ range V w[0]");
    ASSERT_EQ_DBL(w[1], 3.0, 0.0, "dpoevx_ range V w[1]");
    ASSERT_EQ_DBL(w[2], 7.0, 0.0, "dpoevx_ range V preserves tail[0]");
    ASSERT_EQ_DBL(w[3], 6.0, 0.0, "dpoevx_ range V preserves tail[1]");
}

static void test_dpoevx_index_range_uses_one_based_bounds(void) {
    char jobz = 'N';
    char range = 'I';
    char uplo = 'U';
    int n = 4;
    double ap[16] = {
        8.0, 0.0, 0.0, 0.0, 1.0, 6.0, 0.0, 0.0, 2.0, 3.0, 4.0, 0.0, 5.0, 6.0, 7.0, 2.0,
    };
    double vl = 0.0;
    double vu = 0.0;
    int il = 2;
    int iu = 3;
    double abstol = 0.0;
    int m = -1;
    double w[4] = {9.0, 8.0, 7.0, 6.0};
    double z[1] = {5.0};
    int ldz = 4;
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int ifail = 0;
    int info = -1;

    dpoevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, &iwork, &ifail,
            &info);

    ASSERT_EQ_INT(info, 0, "dpoevx_ range I info");
    ASSERT_EQ_INT(m, 2, "dpoevx_ range I m");
    ASSERT_EQ_DBL(w[0], 6.0, 0.0, "dpoevx_ range I w[0]");
    ASSERT_EQ_DBL(w[1], 4.0, 0.0, "dpoevx_ range I w[1]");
    ASSERT_EQ_DBL(w[2], 7.0, 0.0, "dpoevx_ range I preserves tail[0]");
    ASSERT_EQ_DBL(w[3], 6.0, 0.0, "dpoevx_ range I preserves tail[1]");
}

static void test_dpoevx_basic(void) {
    TEST_SUITE("dpoevx_ basic");

    TEST_CASE("rejects negative n");
    test_dpoevx_rejects_negative_n();

    TEST_CASE("rejects ldz smaller than n");
    test_dpoevx_rejects_small_ldz();

    TEST_CASE("zero size preserves outputs");
    test_dpoevx_zero_size_preserves_outputs();

    TEST_CASE("range A copies dense diagonal");
    test_dpoevx_range_all_copies_dense_diagonal();

    TEST_CASE("range V filters diagonal inclusively");
    test_dpoevx_value_range_filters_inclusively();

    TEST_CASE("range I uses one-based inclusive indices");
    test_dpoevx_index_range_uses_one_based_bounds();
}

int main(void) {
    srand(42);
    test_dpoevx_basic();
    print_test_summary("dpoevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
