#include "../test_common.h"

typedef struct {
    double real;
    double imag;
} pzgerfs_complex_t;

extern void pzgerfs_(const char *trans, int *n, int *nrhs, const pzgerfs_complex_t *a, int *ia, int *ja, int *desca,
                     const pzgerfs_complex_t *af, int *iaf, int *jaf, int *descaf, int *ipiv,
                     const pzgerfs_complex_t *b, int *ib, int *jb, int *descb, pzgerfs_complex_t *x, int *ix,
                     int *jx, int *descx, double *ferr, double *berr, pzgerfs_complex_t *work, int *lwork,
                     double *rwork, int *iwork, int *liwork, int *info);

static pzgerfs_complex_t make_pzgerfs_value(double real_part, double imag_part) {
    pzgerfs_complex_t value;

    value.real = real_part;
    value.imag = imag_part;
    return value;
}

static void assert_pzgerfs_eq(pzgerfs_complex_t actual, pzgerfs_complex_t expected, double tolerance) {
    ASSERT_EQ_DBL(actual.real, expected.real, tolerance, "pzgerfs real component mismatch");
    ASSERT_EQ_DBL(actual.imag, expected.imag, tolerance, "pzgerfs imaginary component mismatch");
}

#define PGERFS_LABEL "pzgerfs"
#define PGERFS_TYPE pzgerfs_complex_t
#define PGERFS_REAL_TYPE double
#define PGERFS_CALL pzgerfs_
#define PGERFS_VALUE(real_part, imag_part) make_pzgerfs_value((real_part), (imag_part))
#define PGERFS_ASSERT_REAL_EQ(actual, expected, tolerance) ASSERT_EQ_DBL((actual), (expected), (tolerance), (PGERFS_LABEL " real result mismatch"))
#define PGERFS_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_pzgerfs_eq((actual), (expected), (double)(tolerance))

#include "pgerfs_complex_test_template.h"

int main(void) {
    PGERFS_RUN_COMPLEX_TESTS();
    print_test_summary("pzgerfs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
