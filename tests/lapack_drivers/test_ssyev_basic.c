#define LAPACK_SYEV_REAL_FN ssyev_
#define LAPACK_SYEV_LABEL "ssyev_"
#define LAPACK_SYEV_REAL_TYPE float
#define LAPACK_SYEV_VALUE(value) value##F
#define LAPACK_SYEV_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT(actual, expected, 3.0E-4F, label)

extern void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork, int *info);

#include "lapack_syev_real_test_template.h"

int main(void) {
    test_syev_basic();
    print_test_summary(LAPACK_SYEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
