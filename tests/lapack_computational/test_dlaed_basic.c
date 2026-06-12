/* Test for dlaed_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *indxq,
                   double *rho, int *cutpnt, double *z, double *dlamda, double *w, int *indx, int *indxp, int *coltyp,
                   int *info);

static void test_dlaed_rejects_negative_n(void) {
    int icompq = 0;
    int qsiz = 0;
    int n = -1;
    double d[1] = {1.0};
    double e[1] = {2.0};
    double q[1] = {3.0};
    int ldq = 1;
    double indxq[1] = {4.0};
    double rho = 5.0;
    int cutpnt = 0;
    double z[1] = {6.0};
    double dlamda[1] = {7.0};
    double w[1] = {8.0};
    int indx = 9;
    int indxp = 10;
    int coltyp = 11;
    int info = 0;

    dlaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, &indx, &indxp, &coltyp, &info);

    ASSERT_EQ_INT(info, -3, "dlaed_ negative n info");
}

static void test_dlaed_rejects_short_ldq(void) {
    int icompq = 1;
    int qsiz = 3;
    int n = 2;
    double d[2] = {1.0, 2.0};
    double e[1] = {3.0};
    double q[2] = {4.0, 5.0};
    int ldq = 1;
    double indxq[2] = {6.0, 7.0};
    double rho = 8.0;
    int cutpnt = 1;
    double z[2] = {9.0, 10.0};
    double dlamda[2] = {11.0, 12.0};
    double w[2] = {13.0, 14.0};
    int indx = 15;
    int indxp = 16;
    int coltyp = 17;
    int info = 0;

    dlaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, &indx, &indxp, &coltyp, &info);

    ASSERT_EQ_INT(info, -7, "dlaed_ short ldq info");
}

static void test_dlaed_zero_size_sets_rho_and_preserves_arrays(void) {
    int icompq = 0;
    int qsiz = 0;
    int n = 0;
    double d[1] = {1.0};
    double e[1] = {2.0};
    double q[1] = {3.0};
    int ldq = 0;
    double indxq[1] = {4.0};
    double rho = 5.0;
    int cutpnt = 0;
    double z[1] = {6.0};
    double dlamda[2] = {7.0, 8.0};
    double w[2] = {9.0, 10.0};
    int indx = 11;
    int indxp = 12;
    int coltyp = 13;
    int info = -1;

    dlaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, &indx, &indxp, &coltyp, &info);

    ASSERT_EQ_INT(info, 0, "dlaed_ zero-size info");
    ASSERT_EQ_DBL(rho, 0.0, 0.0, "dlaed_ zero-size rho");
    ASSERT_EQ_DBL(dlamda[0], 7.0, 0.0, "dlaed_ zero-size preserves dlamda[0]");
    ASSERT_EQ_DBL(dlamda[1], 8.0, 0.0, "dlaed_ zero-size preserves dlamda[1]");
    ASSERT_EQ_DBL(w[0], 9.0, 0.0, "dlaed_ zero-size preserves w[0]");
    ASSERT_EQ_DBL(w[1], 10.0, 0.0, "dlaed_ zero-size preserves w[1]");
}

static void test_dlaed_copies_d_into_dlamda_and_zeroes_w(void) {
    int icompq = 1;
    int qsiz = 4;
    int n = 3;
    double d[3] = {4.0, -2.5, 7.25};
    double e[2] = {1.0, 2.0};
    double q[9] = {
        1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
    };
    int ldq = 3;
    double indxq[3] = {3.0, 1.0, 2.0};
    double rho = -9.0;
    int cutpnt = 1;
    double z[3] = {5.0, 6.0, 7.0};
    double dlamda[4] = {99.0, 98.0, 97.0, 96.0};
    double w[4] = {95.0, 94.0, 93.0, 92.0};
    int indx[3] = {8, 9, 10};
    int indxp[3] = {11, 12, 13};
    int coltyp[3] = {14, 15, 16};
    int info = -1;

    dlaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, indx, indxp, coltyp, &info);

    ASSERT_EQ_INT(info, 0, "dlaed_ valid info");
    ASSERT_EQ_DBL(rho, 0.0, 0.0, "dlaed_ valid rho");
    ASSERT_EQ_DBL(dlamda[0], 4.0, 0.0, "dlaed_ valid dlamda[0]");
    ASSERT_EQ_DBL(dlamda[1], -2.5, 0.0, "dlaed_ valid dlamda[1]");
    ASSERT_EQ_DBL(dlamda[2], 7.25, 0.0, "dlaed_ valid dlamda[2]");
    ASSERT_EQ_DBL(dlamda[3], 96.0, 0.0, "dlaed_ valid preserves dlamda tail");
    ASSERT_EQ_DBL(w[0], 0.0, 0.0, "dlaed_ valid w[0]");
    ASSERT_EQ_DBL(w[1], 0.0, 0.0, "dlaed_ valid w[1]");
    ASSERT_EQ_DBL(w[2], 0.0, 0.0, "dlaed_ valid w[2]");
    ASSERT_EQ_DBL(w[3], 92.0, 0.0, "dlaed_ valid preserves w tail");
}

static void test_dlaed_basic(void) {
    TEST_SUITE("dlaed_ basic");

    TEST_CASE("rejects negative n");
    test_dlaed_rejects_negative_n();

    TEST_CASE("rejects ldz smaller than n");
    test_dlaed_rejects_short_ldq();

    TEST_CASE("zero size preserves arrays and clears rho");
    test_dlaed_zero_size_sets_rho_and_preserves_arrays();

    TEST_CASE("valid input copies d into dlamda and zeroes w");
    test_dlaed_copies_d_into_dlamda_and_zeroes_w();
}

int main(void) {
    srand(42);
    test_dlaed_basic();
    print_test_summary("dlaed_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
