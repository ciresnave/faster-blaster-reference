#include "../test_common.h"

typedef struct {
    double real;
    double imag;
} pzgelsy_complex_t;

extern void pzgelsy_(int *m, int *n, int *nrhs, pzgelsy_complex_t *a, int *ia, int *ja, int *desca,
                     pzgelsy_complex_t *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank,
                     pzgelsy_complex_t *work, int *lwork, double *rwork, int *info);

static pzgelsy_complex_t make_pzgelsy_value(double real_part, double imag_part) {
    pzgelsy_complex_t value;

    value.real = real_part;
    value.imag = imag_part;
    return value;
}

static void assert_pzgelsy_eq(pzgelsy_complex_t actual, pzgelsy_complex_t expected, double tolerance) {
    ASSERT_EQ_DBL(actual.real, expected.real, tolerance, "pzgelsy real component mismatch");
    ASSERT_EQ_DBL(actual.imag, expected.imag, tolerance, "pzgelsy imaginary component mismatch");
}

#define PGELSY_LABEL "pzgelsy"
#define PGELSY_TYPE pzgelsy_complex_t
#define PGELSY_REAL_TYPE double
#define PGELSY_CALL pzgelsy_
#define PGELSY_VALUE(real_part, imag_part) make_pzgelsy_value((real_part), (imag_part))
#define PGELSY_QUERY_VALUE(buffer) ((buffer)[0].real)
#define PGELSY_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_pzgelsy_eq((actual), (expected), (double)(tolerance))

#include "pgelsy_complex_test_template.h"

int main(void) {
    PGELSY_RUN_COMPLEX_TESTS();
    print_test_summary("pzgelsy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}