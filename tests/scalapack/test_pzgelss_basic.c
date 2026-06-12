#include "../test_common.h"

typedef struct {
    double real;
    double imag;
} pzgelss_complex_t;

extern void pzgelss_(int *m, int *n, int *nrhs, pzgelss_complex_t *a, int *ia, int *ja, int *desca,
                     pzgelss_complex_t *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank,
                     pzgelss_complex_t *work, int *lwork, double *rwork, int *info);

static pzgelss_complex_t make_pzgelss_value(double real_part, double imag_part) {
    pzgelss_complex_t value;

    value.real = real_part;
    value.imag = imag_part;
    return value;
}

static void assert_pzgelss_eq(pzgelss_complex_t actual, pzgelss_complex_t expected, double tolerance) {
    ASSERT_EQ_DBL(actual.real, expected.real, tolerance, "pzgelss real component mismatch");
    ASSERT_EQ_DBL(actual.imag, expected.imag, tolerance, "pzgelss imaginary component mismatch");
}

#define PGELSS_LABEL "pzgelss"
#define PGELSS_TYPE pzgelss_complex_t
#define PGELSS_REAL_TYPE double
#define PGELSS_CALL pzgelss_
#define PGELSS_VALUE(real_part, imag_part) make_pzgelss_value((real_part), (imag_part))
#define PGELSS_QUERY_VALUE(buffer) ((buffer)[0].real)
#define PGELSS_ASSERT_REAL_EQ(actual, expected, tolerance) ASSERT_EQ_DBL((actual), (expected), (tolerance), (PGELSS_LABEL " real result mismatch"))
#define PGELSS_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_pzgelss_eq((actual), (expected), (double)(tolerance))

#include "pgelss_complex_test_template.h"

int main(void) {
    PGELSS_RUN_COMPLEX_TESTS();
    print_test_summary("pzgelss");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}