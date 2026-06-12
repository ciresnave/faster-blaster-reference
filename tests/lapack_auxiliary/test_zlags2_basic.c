/* Test for zlags2_ - 2x2 unitary matrices for generalized SVD (complex double) */
#define _USE_MATH_DEFINES
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zlags2_(int *upper, double *a1, double _Complex *a2, double *a3, double *b1, double _Complex *b2,
                    double *b3, double *csu, double _Complex *snu, double *csv, double _Complex *snv, double *csq,
                    double _Complex *snq);

#define TOL 1e-12

static double _Complex make_cmplx(double re, double im) {
    double _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

static void check_unitary(double cs, double _Complex sn, const char *name) {
    double norm = cs * cs + creal(sn) * creal(sn) + cimag(sn) * cimag(sn);
    ASSERT_EQ_DBL(norm, 1.0, TOL, name);
}

static void assert_parallel_rows(double _Complex left0, double _Complex left1, double _Complex right0,
                                 double _Complex right1, const char *label) {
    double determinant = cabs(left0 * right1 - left1 * right0);
    char msg[128];

    snprintf(msg, sizeof(msg), "%s: rows stay parallel", label);
    ASSERT_EQ_DBL(determinant, 0.0, TOL, msg);
}

static void verify_upper(double a1, double _Complex a2, double a3, double b1, double _Complex b2, double b3, double csu,
                         double _Complex snu, double csv, double _Complex snv, double csq, double _Complex snq,
                         const char *label) {
    double _Complex snu_conj = conj(snu);
    double _Complex snv_conj = conj(snv);
    double _Complex snq_conj = conj(snq);
    /* (U^H*A*Q)(0,1): U^H row 0 = [csu, -snu] */
    double _Complex ua00 = csu * a1;
    double _Complex ua01 = csu * a2 - snu * a3;
    double _Complex r01 = ua00 * snq + ua01 * csq;
    double _Complex ua10 = snu_conj * a1;
    double _Complex ua11 = snu_conj * a2 + csu * a3;
    double _Complex r10 = ua10 * csq - ua11 * snq_conj;
    double _Complex r11 = ua10 * snq + ua11 * csq;

    /* (V^H*B*Q)(0,1): V^H row 0 = [csv, -snv] */
    double _Complex vb00 = csv * b1;
    double _Complex vb01 = csv * b2 - snv * b3;
    double _Complex s01 = vb00 * snq + vb01 * csq;
    double _Complex vb10 = snv_conj * b1;
    double _Complex vb11 = snv_conj * b2 + csv * b3;
    double _Complex s10 = vb10 * csq - vb11 * snq_conj;
    double _Complex s11 = vb10 * snq + vb11 * csq;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: |(U^H*A*Q)(0,1)| ~ 0", label);
    ASSERT_EQ_DBL(cabs(r01), 0.0, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: |(V^H*B*Q)(0,1)| ~ 0", label);
    ASSERT_EQ_DBL(cabs(s01), 0.0, TOL, msg);
    assert_parallel_rows(r10, r11, s10, s11, label);
}

static void verify_lower(double a1, double _Complex a2, double a3, double b1, double _Complex b2, double b3, double csu,
                         double _Complex snu, double csv, double _Complex snv, double csq, double _Complex snq,
                         const char *label) {
    double _Complex ua00 = csu * a1 - snu * a2;
    double _Complex ua01 = -snu * a3;
    double _Complex snq_conj = conj(snq);

    /* (U^H*A*Q)(1,0): U^H row 1 = [conj(snu), csu] */
    double _Complex ua10 = conj(snu) * a1 + csu * a2;
    double _Complex ua11 = csu * a3;
    double _Complex r00 = ua00 * csq - ua01 * snq_conj;
    double _Complex r01 = ua00 * snq + ua01 * csq;
    double _Complex r10 = ua10 * csq - ua11 * snq_conj;

    /* (V^H*B*Q)(1,0) */
    double _Complex vb00 = csv * b1 - snv * b2;
    double _Complex vb01 = -snv * b3;
    double _Complex vb10 = conj(snv) * b1 + csv * b2;
    double _Complex vb11 = csv * b3;
    double _Complex s00 = vb00 * csq - vb01 * snq_conj;
    double _Complex s01 = vb00 * snq + vb01 * csq;
    double _Complex s10 = vb10 * csq - vb11 * snq_conj;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: |(U^H*A*Q)(1,0)| ~ 0", label);
    ASSERT_EQ_DBL(cabs(r10), 0.0, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: |(V^H*B*Q)(1,0)| ~ 0", label);
    ASSERT_EQ_DBL(cabs(s10), 0.0, TOL, msg);
    assert_parallel_rows(r00, r01, s00, s01, label);
}

static void test_transposed_layout_pair(void) {
    TEST_CASE("Transposed layout: upper and lower forms of the same complex pencil");
    int upper = 1;
    int lower = 0;
    double a1 = -1.5, a3 = 2.5;
    double _Complex a2 = make_cmplx(0.75, -0.5);
    double b1 = 0.5, b3 = 3.0;
    double _Complex b2 = make_cmplx(-1.25, 0.25);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    double t_csu, t_csv, t_csq;
    double _Complex t_snu, t_snv, t_snq;

    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper transposed layout)");
    check_unitary(csv, snv, "V unitary (upper transposed layout)");
    check_unitary(csq, snq, "Q unitary (upper transposed layout)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper transposed layout");

    zlags2_(&lower, &a1, &a2, &a3, &b1, &b2, &b3, &t_csu, &t_snu, &t_csv, &t_snv, &t_csq, &t_snq);
    check_unitary(t_csu, t_snu, "U unitary (lower transposed layout)");
    check_unitary(t_csv, t_snv, "V unitary (lower transposed layout)");
    check_unitary(t_csq, t_snq, "Q unitary (lower transposed layout)");
    verify_lower(a1, a2, a3, b1, b2, b3, t_csu, t_snu, t_csv, t_snv, t_csq, t_snq, "lower transposed layout");
}

static void test_upper_identity(void) {
    TEST_CASE("Upper: identity-like A and B");
    int upper = 1;
    double a1 = 1.0, a3 = 1.0;
    double _Complex a2 = make_cmplx(0.0, 0.0);
    double b1 = 1.0, b3 = 1.0;
    double _Complex b2 = make_cmplx(0.0, 0.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper identity)");
    check_unitary(csv, snv, "V unitary (upper identity)");
    check_unitary(csq, snq, "Q unitary (upper identity)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper identity");
}

static void test_upper_diagonal(void) {
    TEST_CASE("Upper: diagonal with different values");
    int upper = 1;
    double a1 = 3.0, a3 = 2.0;
    double _Complex a2 = make_cmplx(0.0, 0.0);
    double b1 = 1.0, b3 = 4.0;
    double _Complex b2 = make_cmplx(0.0, 0.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper diag)");
    check_unitary(csv, snv, "V unitary (upper diag)");
    check_unitary(csq, snq, "Q unitary (upper diag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper diag");
}

static void test_upper_real_offdiag(void) {
    TEST_CASE("Upper: real off-diagonal");
    int upper = 1;
    double a1 = 2.0, a3 = 3.0;
    double _Complex a2 = make_cmplx(1.5, 0.0);
    double b1 = 1.0, b3 = 2.0;
    double _Complex b2 = make_cmplx(0.5, 0.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper real offdiag)");
    check_unitary(csv, snv, "V unitary (upper real offdiag)");
    check_unitary(csq, snq, "Q unitary (upper real offdiag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper real offdiag");
}

static void test_upper_complex_offdiag(void) {
    TEST_CASE("Upper: complex off-diagonal");
    int upper = 1;
    double a1 = 2.0, a3 = 3.0;
    double _Complex a2 = make_cmplx(1.0, 2.0);
    double b1 = 1.0, b3 = 2.0;
    double _Complex b2 = make_cmplx(0.5, -1.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper complex)");
    check_unitary(csv, snv, "V unitary (upper complex)");
    check_unitary(csq, snq, "Q unitary (upper complex)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper complex");
}

static void test_upper_large_offdiag(void) {
    TEST_CASE("Upper: large complex off-diagonal");
    int upper = 1;
    double a1 = 1.0, a3 = 1.0;
    double _Complex a2 = make_cmplx(50.0, 50.0);
    double b1 = 1.0, b3 = 1.0;
    double _Complex b2 = make_cmplx(25.0, -25.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper large)");
    check_unitary(csv, snv, "V unitary (upper large)");
    check_unitary(csq, snq, "Q unitary (upper large)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper large");
}

static void test_lower_identity(void) {
    TEST_CASE("Lower: identity-like A and B");
    int upper = 0;
    double a1 = 1.0, a3 = 1.0;
    double _Complex a2 = make_cmplx(0.0, 0.0);
    double b1 = 1.0, b3 = 1.0;
    double _Complex b2 = make_cmplx(0.0, 0.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower identity)");
    check_unitary(csv, snv, "V unitary (lower identity)");
    check_unitary(csq, snq, "Q unitary (lower identity)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower identity");
}

static void test_lower_real_offdiag(void) {
    TEST_CASE("Lower: real off-diagonal");
    int upper = 0;
    double a1 = 2.0, a3 = 3.0;
    double _Complex a2 = make_cmplx(1.5, 0.0);
    double b1 = 1.0, b3 = 2.0;
    double _Complex b2 = make_cmplx(0.5, 0.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower real offdiag)");
    check_unitary(csv, snv, "V unitary (lower real offdiag)");
    check_unitary(csq, snq, "Q unitary (lower real offdiag)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower real offdiag");
}

static void test_lower_complex_offdiag(void) {
    TEST_CASE("Lower: complex off-diagonal");
    int upper = 0;
    double a1 = 2.0, a3 = 3.0;
    double _Complex a2 = make_cmplx(1.0, -2.0);
    double b1 = 1.0, b3 = 2.0;
    double _Complex b2 = make_cmplx(-0.5, 1.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower complex)");
    check_unitary(csv, snv, "V unitary (lower complex)");
    check_unitary(csq, snq, "Q unitary (lower complex)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower complex");
}

static void test_upper_negative_diag(void) {
    TEST_CASE("Upper: negative diagonal elements");
    int upper = 1;
    double a1 = -2.0, a3 = -3.0;
    double _Complex a2 = make_cmplx(1.0, 0.5);
    double b1 = -1.0, b3 = 4.0;
    double _Complex b2 = make_cmplx(-0.5, 0.0);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper negative)");
    check_unitary(csv, snv, "V unitary (upper negative)");
    check_unitary(csq, snq, "Q unitary (upper negative)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper negative");
}

static void test_lower_asymmetric(void) {
    TEST_CASE("Lower: asymmetric A and B");
    int upper = 0;
    double a1 = 5.0, a3 = 0.01;
    double _Complex a2 = make_cmplx(0.1, -0.1);
    double b1 = 0.01, b3 = 5.0;
    double _Complex b2 = make_cmplx(0.1, 0.1);
    double csu, csv, csq;
    double _Complex snu, snv, snq;
    zlags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower asymmetric)");
    check_unitary(csv, snv, "V unitary (lower asymmetric)");
    check_unitary(csq, snq, "Q unitary (lower asymmetric)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower asymmetric");
}

int main(void) {
    srand(42);
    TEST_SUITE("zlags2_ basic");
    test_upper_identity();
    test_upper_diagonal();
    test_upper_real_offdiag();
    test_upper_complex_offdiag();
    test_upper_large_offdiag();
    test_lower_identity();
    test_lower_real_offdiag();
    test_lower_complex_offdiag();
    test_upper_negative_diag();
    test_lower_asymmetric();
    test_transposed_layout_pair();
    print_test_summary("zlags2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
