#include "../test_common.h"

extern void pdgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab,
                    int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);

#define PGBTRS_LABEL "pdgbtrs"
#define PGBTRS_SCALAR_TYPE double
#define PGBTRS_CALL pdgbtrs
#define PGBTRS_TWO 2.0
#define PGBTRS_FOUR 4.0
#define PGBTRS_EIGHT 8.0
#define PGBTRS_SENTINEL (-123.25)
#define PGBTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "pgbtrs_complex_test_template.h"

int main(void) {
    PGBTRS_RUN_COMPLEX_TESTS();
    print_test_summary("pdgbtrs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}