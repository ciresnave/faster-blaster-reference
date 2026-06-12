#include "../test_common.h"

extern void zlauu2_(char *uplo, int *n, double _Complex *a, int *lda, int *info);

#define LAUU2_LABEL "zlauu2"
#define LAUU2_SCALAR_TYPE double _Complex
#define LAUU2_CALL zlauu2_
#define LAUU2_VALUE(real, imag) cset((double)(real), (double)(imag))
#define LAUU2_REAL_PART(value) creal(value)
#define LAUU2_IMAG_PART(value) cimag(value)
#define LAUU2_ASSERT_PART_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (double)(expected), 1.0e-12, (label))

#include "lauu2_complex_test_template.h"

int main(void) {
    LAUU2_RUN_COMPLEX_TESTS();
    print_test_summary("zlauu2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
