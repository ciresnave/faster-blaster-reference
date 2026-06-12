#include "../test_common.h"
#include <math.h>

typedef struct {
    double real;
    double imag;
} pgghrd_complex_double_t;

extern void pzgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, pgghrd_complex_double_t *a,
                     int *ia, int *ja, int *desca, pgghrd_complex_double_t *b, int *ib, int *jb, int *descb,
                     pgghrd_complex_double_t *q, int *iq, int *jq, int *descq, pgghrd_complex_double_t *z, int *iz,
                     int *jz, int *descz, int *info);

static pgghrd_complex_double_t make_pgghrd_complex_double(double real_part, double imag_part) {
    pgghrd_complex_double_t value;

    value.real = real_part;
    value.imag = imag_part;
    return value;
}

#define PGGHRD_LABEL "pzgghrd"
#define PGGHRD_REAL_TYPE double
#define PGGHRD_COMPLEX_TYPE pgghrd_complex_double_t
#define PGGHRD_CALL pzgghrd_
#define PGGHRD_VALUE(real_part, imag_part) make_pgghrd_complex_double((real_part), (imag_part))
#define PGGHRD_ABS(value) hypot((value).real, (value).imag)
#define PGGHRD_REAL_PART(value) ((value).real)
#define PGGHRD_IMAG_PART(value) ((value).imag)

#include "pgghrd_complex_test_template.h"

int main(void) {
    PGGHRD_RUN_COMPLEX_TESTS();
    print_test_summary("pzgghrd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}