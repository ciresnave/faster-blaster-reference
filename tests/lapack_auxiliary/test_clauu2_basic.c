#include "../test_common.h"

extern void clauu2_(char *uplo, int *n, float _Complex *a, int *lda, int *info);

#define LAUU2_LABEL "clauu2"
#define LAUU2_SCALAR_TYPE float _Complex
#define LAUU2_CALL clauu2_
#define LAUU2_VALUE(real, imag) csetf((float)(real), (float)(imag))
#define LAUU2_REAL_PART(value) crealf(value)
#define LAUU2_IMAG_PART(value) cimagf(value)
#define LAUU2_ASSERT_PART_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (float)(expected), 1.0e-5F, (label))

#include "lauu2_complex_test_template.h"

int main(void) {
    LAUU2_RUN_COMPLEX_TESTS();
    print_test_summary("clauu2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
