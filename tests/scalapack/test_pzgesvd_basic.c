#include "../test_common.h"

typedef struct {
    double real;
    double imag;
} pzgesvd_complex_t;

extern void pzgesvd_(const char *jobu, const char *jobvt, int *m, int *n, pzgesvd_complex_t *a, int *ia, int *ja,
                     int *desca, double *s, pzgesvd_complex_t *u, int *iu, int *ju, int *descu, pzgesvd_complex_t *vt,
                     int *ivt, int *jvt, int *descvt, pzgesvd_complex_t *work, int *lwork, double *rwork, int *info);

static pzgesvd_complex_t make_pzgesvd_value(double real_part, double imag_part) {
    pzgesvd_complex_t value;

    value.real = real_part;
    value.imag = imag_part;
    return value;
}

#define PGESVD_LABEL "pzgesvd"
#define PGESVD_REAL_TYPE double
#define PGESVD_COMPLEX_TYPE pzgesvd_complex_t
#define PGESVD_CALL pzgesvd_
#define PGESVD_VALUE(real_part, imag_part) make_pzgesvd_value((real_part), (imag_part))
#define PGESVD_QUERY_VALUE(work_array) ((work_array)[0].real)

#include "pgesvd_complex_test_template.h"

int main(void) {
    PGESVD_RUN_COMPLEX_TESTS();
    print_test_summary("pzgesvd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}