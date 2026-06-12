#include "../test_common.h"

extern void pdgbtrf(int *n, int *kl, int *ku, double *ab, int *iab, int *jab, int *descab, int *ipiv,
                    int *info);

#define PGBTRF_LABEL "pdgbtrf"
#define PGBTRF_SCALAR_TYPE double
#define PGBTRF_CALL pdgbtrf
#define PGBTRF_FOUR 4.0
#define PGBTRF_SENTINEL (-123.25)
#define PGBTRF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "pgbtrf_complex_test_template.h"

int main(void) {
    PGBTRF_RUN_COMPLEX_TESTS();
    print_test_summary("pdgbtrf");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}