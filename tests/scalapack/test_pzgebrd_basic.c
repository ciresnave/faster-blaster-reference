#include "../test_common.h"

extern void pzgebrd_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double _Complex *tauq, double _Complex *taup, double _Complex *work, int *lwork, int *info);

static double _Complex make_pzgebrd_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define PGEBRD_LABEL "pzgebrd"
#define PGEBRD_REAL_TYPE double
#define PGEBRD_SCALAR_TYPE double _Complex
#define PGEBRD_CALL pzgebrd_
#define PGEBRD_MAKE make_pzgebrd_zc
#define PGEBRD_NEG_ZERO (-0.0)
#define PGEBRD_WORK_REAL(value) creal(value)
#define PGEBRD_WORK_IMAG(value) cimag(value)
#define PGEBRD_COMPARE_ARRAY(actual, expected, count) compare_complex_double_array_ieee((actual), (expected), (count), 0.0)
#define PGEBRD_COMPARE_REAL_ARRAY(actual, expected, count) compare_double_array_ieee((actual), (expected), (count), 0.0)
#define PGEBRD_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 0.0), (label))
#define PGEBRD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 0.0, (label))

#include "pgebrd_complex_test_template.h"

int main(void) {
    PGEBRD_RUN_COMPLEX_TESTS();
    print_test_summary("pzgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}