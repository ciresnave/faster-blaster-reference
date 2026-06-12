/* Test for dlags2_ - 2x2 orthogonal matrices for generalized SVD (double precision) */
#define _USE_MATH_DEFINES
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void dlags2_(int *upper, double *a1, double *a2, double *a3, double *b1, double *b2, double *b3, double *csu,
                    double *snu, double *csv, double *snv, double *csq, double *snq);

#define TOL 1e-12

static void check_orthogonal(double cs, double sn, const char *name) {
    double norm = cs * cs + sn * sn;
    ASSERT_EQ_DBL(norm, 1.0, TOL, name);
}

static void assert_parallel_rows(double left0, double left1, double right0, double right1, const char *label) {
    double determinant = left0 * right1 - left1 * right0;
    char msg[128];

    snprintf(msg, sizeof(msg), "%s: rows stay parallel", label);
    ASSERT_EQ_DBL(determinant, 0.0, TOL, msg);
}

static void verify_upper(double a1, double a2, double a3, double b1, double b2, double b3, double csu, double snu,
                         double csv, double snv, double csq, double snq, const char *label) {
    double ua00 = csu * a1;
    double ua01 = csu * a2 - snu * a3;
    double r01 = ua00 * snq + ua01 * csq;
    double ua10 = snu * a1;
    double ua11 = snu * a2 + csu * a3;
    double r10 = ua10 * csq - ua11 * snq;
    double r11 = ua10 * snq + ua11 * csq;

    double vb00 = csv * b1;
    double vb01 = csv * b2 - snv * b3;
    double s01 = vb00 * snq + vb01 * csq;
    double vb10 = snv * b1;
    double vb11 = snv * b2 + csv * b3;
    double s10 = vb10 * csq - vb11 * snq;
    double s11 = vb10 * snq + vb11 * csq;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: (U^T*A*Q)(0,1) ~ 0", label);
    ASSERT_EQ_DBL(r01, 0.0, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: (V^T*B*Q)(0,1) ~ 0", label);
    ASSERT_EQ_DBL(s01, 0.0, TOL, msg);
    assert_parallel_rows(r10, r11, s10, s11, label);
}

static void verify_lower(double a1, double a2, double a3, double b1, double b2, double b3, double csu, double snu,
                         double csv, double snv, double csq, double snq, const char *label) {
    double ua00 = csu * a1 - snu * a2;
    double ua01 = -snu * a3;
    double ua10 = snu * a1 + csu * a2;
    double ua11 = csu * a3;
    double r00 = ua00 * csq - ua01 * snq;
    double r01 = ua00 * snq + ua01 * csq;
    double r10 = ua10 * csq - ua11 * snq;

    double vb00 = csv * b1 - snv * b2;
    double vb01 = -snv * b3;
    double vb10 = snv * b1 + csv * b2;
    double vb11 = csv * b3;
    double s00 = vb00 * csq - vb01 * snq;
    double s01 = vb00 * snq + vb01 * csq;
    double s10 = vb10 * csq - vb11 * snq;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: (U^T*A*Q)(1,0) ~ 0", label);
    ASSERT_EQ_DBL(r10, 0.0, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: (V^T*B*Q)(1,0) ~ 0", label);
    ASSERT_EQ_DBL(s10, 0.0, TOL, msg);
    assert_parallel_rows(r00, r01, s00, s01, label);
}

static void test_transposed_layout_pair(void) {
    TEST_CASE("Transposed layout: upper and lower forms of the same pencil");
    int upper = 1;
    int lower = 0;
    double a1 = -1.5, a2 = 0.75, a3 = 2.5;
    double b1 = 0.5, b2 = -1.25, b3 = 3.0;
    double csu, snu, csv, snv, csq, snq;
    double t_csu, t_snu, t_csv, t_snv, t_csq, t_snq;

    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper transposed layout)");
    check_orthogonal(csv, snv, "V orthogonal (upper transposed layout)");
    check_orthogonal(csq, snq, "Q orthogonal (upper transposed layout)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper transposed layout");

    dlags2_(&lower, &a1, &a2, &a3, &b1, &b2, &b3, &t_csu, &t_snu, &t_csv, &t_snv, &t_csq, &t_snq);
    check_orthogonal(t_csu, t_snu, "U orthogonal (lower transposed layout)");
    check_orthogonal(t_csv, t_snv, "V orthogonal (lower transposed layout)");
    check_orthogonal(t_csq, t_snq, "Q orthogonal (lower transposed layout)");
    verify_lower(a1, a2, a3, b1, b2, b3, t_csu, t_snu, t_csv, t_snv, t_csq, t_snq, "lower transposed layout");
}

static void test_upper_identity(void) {
    TEST_CASE("Upper: identity-like A and B");
    int upper = 1;
    double a1 = 1.0, a2 = 0.0, a3 = 1.0;
    double b1 = 1.0, b2 = 0.0, b3 = 1.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper identity)");
    check_orthogonal(csv, snv, "V orthogonal (upper identity)");
    check_orthogonal(csq, snq, "Q orthogonal (upper identity)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper identity");
}

static void test_upper_diagonal(void) {
    TEST_CASE("Upper: diagonal with different values");
    int upper = 1;
    double a1 = 3.0, a2 = 0.0, a3 = 2.0;
    double b1 = 1.0, b2 = 0.0, b3 = 4.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper diag)");
    check_orthogonal(csv, snv, "V orthogonal (upper diag)");
    check_orthogonal(csq, snq, "Q orthogonal (upper diag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper diag");
}

static void test_upper_general(void) {
    TEST_CASE("Upper: general triangular");
    int upper = 1;
    double a1 = 2.0, a2 = 1.5, a3 = 3.0;
    double b1 = 1.0, b2 = 0.5, b3 = 2.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper general)");
    check_orthogonal(csv, snv, "V orthogonal (upper general)");
    check_orthogonal(csq, snq, "Q orthogonal (upper general)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper general");
}

static void test_upper_large_offdiag(void) {
    TEST_CASE("Upper: large off-diagonal");
    int upper = 1;
    double a1 = 1.0, a2 = 100.0, a3 = 1.0;
    double b1 = 1.0, b2 = 50.0, b3 = 1.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper large offdiag)");
    check_orthogonal(csv, snv, "V orthogonal (upper large offdiag)");
    check_orthogonal(csq, snq, "Q orthogonal (upper large offdiag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper large offdiag");
}

static void test_lower_identity(void) {
    TEST_CASE("Lower: identity-like A and B");
    int upper = 0;
    double a1 = 1.0, a2 = 0.0, a3 = 1.0;
    double b1 = 1.0, b2 = 0.0, b3 = 1.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower identity)");
    check_orthogonal(csv, snv, "V orthogonal (lower identity)");
    check_orthogonal(csq, snq, "Q orthogonal (lower identity)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower identity");
}

static void test_lower_general(void) {
    TEST_CASE("Lower: general triangular");
    int upper = 0;
    double a1 = 2.0, a2 = 1.5, a3 = 3.0;
    double b1 = 1.0, b2 = 0.5, b3 = 2.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower general)");
    check_orthogonal(csv, snv, "V orthogonal (lower general)");
    check_orthogonal(csq, snq, "Q orthogonal (lower general)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower general");
}

static void test_lower_large_offdiag(void) {
    TEST_CASE("Lower: large off-diagonal");
    int upper = 0;
    double a1 = 1.0, a2 = 100.0, a3 = 1.0;
    double b1 = 1.0, b2 = 50.0, b3 = 1.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower large offdiag)");
    check_orthogonal(csv, snv, "V orthogonal (lower large offdiag)");
    check_orthogonal(csq, snq, "Q orthogonal (lower large offdiag)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower large offdiag");
}

static void test_upper_negative(void) {
    TEST_CASE("Upper: negative diagonal elements");
    int upper = 1;
    double a1 = -2.0, a2 = 1.0, a3 = -3.0;
    double b1 = -1.0, b2 = -0.5, b3 = 4.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper negative)");
    check_orthogonal(csv, snv, "V orthogonal (upper negative)");
    check_orthogonal(csq, snq, "Q orthogonal (upper negative)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper negative");
}

static void test_upper_small(void) {
    TEST_CASE("Upper: small values");
    int upper = 1;
    double a1 = 1e-12, a2 = 1e-13, a3 = 1e-12;
    double b1 = 1e-12, b2 = 0.0, b3 = 1e-12;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper small)");
    check_orthogonal(csv, snv, "V orthogonal (upper small)");
    check_orthogonal(csq, snq, "Q orthogonal (upper small)");
}

static void test_lower_asymmetric(void) {
    TEST_CASE("Lower: asymmetric A and B");
    int upper = 0;
    double a1 = 5.0, a2 = 0.1, a3 = 0.01;
    double b1 = 0.01, b2 = 0.1, b3 = 5.0;
    double csu, snu, csv, snv, csq, snq;
    dlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower asymmetric)");
    check_orthogonal(csv, snv, "V orthogonal (lower asymmetric)");
    check_orthogonal(csq, snq, "Q orthogonal (lower asymmetric)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower asymmetric");
}

int main(void) {
    srand(42);
    TEST_SUITE("dlags2_ basic");
    test_upper_identity();
    test_upper_diagonal();
    test_upper_general();
    test_upper_large_offdiag();
    test_lower_identity();
    test_lower_general();
    test_lower_large_offdiag();
    test_upper_negative();
    test_upper_small();
    test_lower_asymmetric();
    test_transposed_layout_pair();
    print_test_summary("dlags2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
