#include "../test_common.h"

extern void pcgebrd_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float _Complex *tauq, float _Complex *taup, float _Complex *work, int *lwork, int *info);

static float _Complex make_pcgebrd_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define PGEBRD_LABEL "pcgebrd"
#define PGEBRD_REAL_TYPE float
#define PGEBRD_SCALAR_TYPE float _Complex
#define PGEBRD_CALL pcgebrd_
#define PGEBRD_MAKE make_pcgebrd_cf
#define PGEBRD_NEG_ZERO (-0.0F)
#define PGEBRD_WORK_REAL(value) crealf(value)
#define PGEBRD_WORK_IMAG(value) cimagf(value)
#define PGEBRD_COMPARE_ARRAY(actual, expected, count) compare_complex_float_array_ieee((actual), (expected), (count), 0.0F)
#define PGEBRD_COMPARE_REAL_ARRAY(actual, expected, count) compare_float_array_ieee((actual), (expected), (count), 0.0F)
#define PGEBRD_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 0.0F), (label))
#define PGEBRD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 0.0F, (label))

#include "pgebrd_complex_test_template.h"

int main(void) {
    PGEBRD_RUN_COMPLEX_TESTS();
    print_test_summary("pcgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
