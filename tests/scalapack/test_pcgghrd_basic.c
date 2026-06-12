#include "../test_common.h"
#include <math.h>

typedef struct {
    float real;
    float imag;
} pgghrd_complex_float_t;

extern void pcgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, pgghrd_complex_float_t *a,
                     int *ia, int *ja, int *desca, pgghrd_complex_float_t *b, int *ib, int *jb, int *descb,
                     pgghrd_complex_float_t *q, int *iq, int *jq, int *descq, pgghrd_complex_float_t *z, int *iz,
                     int *jz, int *descz, int *info);

static pgghrd_complex_float_t make_pgghrd_complex_float(double real_part, double imag_part) {
    pgghrd_complex_float_t value;

    value.real = (float)real_part;
    value.imag = (float)imag_part;
    return value;
}

#define PGGHRD_LABEL "pcgghrd"
#define PGGHRD_REAL_TYPE float
#define PGGHRD_COMPLEX_TYPE pgghrd_complex_float_t
#define PGGHRD_CALL pcgghrd_
#define PGGHRD_VALUE(real_part, imag_part) make_pgghrd_complex_float((real_part), (imag_part))
#define PGGHRD_ABS(value) hypotf((value).real, (value).imag)
#define PGGHRD_REAL_PART(value) ((value).real)
#define PGGHRD_IMAG_PART(value) ((value).imag)

#include "pgghrd_complex_test_template.h"

int main(void) {
    PGGHRD_RUN_COMPLEX_TESTS();
    print_test_summary("pcgghrd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}