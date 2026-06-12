#include "../test_common.h"

typedef struct {
    float real;
    float imag;
} pcgesvd_complex_t;

extern void pcgesvd_(const char *jobu, const char *jobvt, int *m, int *n, pcgesvd_complex_t *a, int *ia, int *ja,
                     int *desca, float *s, pcgesvd_complex_t *u, int *iu, int *ju, int *descu, pcgesvd_complex_t *vt,
                     int *ivt, int *jvt, int *descvt, pcgesvd_complex_t *work, int *lwork, float *rwork, int *info);

static pcgesvd_complex_t make_pcgesvd_value(double real_part, double imag_part) {
    pcgesvd_complex_t value;

    value.real = (float)real_part;
    value.imag = (float)imag_part;
    return value;
}

#define PGESVD_LABEL "pcgesvd"
#define PGESVD_REAL_TYPE float
#define PGESVD_COMPLEX_TYPE pcgesvd_complex_t
#define PGESVD_CALL pcgesvd_
#define PGESVD_VALUE(real_part, imag_part) make_pcgesvd_value((real_part), (imag_part))
#define PGESVD_QUERY_VALUE(work_array) ((work_array)[0].real)

#include "pgesvd_complex_test_template.h"

int main(void) {
    PGESVD_RUN_COMPLEX_TESTS();
    print_test_summary("pcgesvd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}