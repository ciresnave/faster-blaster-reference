#define LAPACK_SYEV_REAL_FN dsyev_
#define LAPACK_SYEV_LABEL "dsyev_"
#define LAPACK_SYEV_REAL_TYPE double
#define LAPACK_SYEV_VALUE(value) value
#define LAPACK_SYEV_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL(actual, expected, 3.0E-12, label)

extern void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda, double *w, double *work, int *lwork, int *info);

#include "lapack_syev_real_test_template.h"

int main(void) {
    test_syev_basic();
    print_test_summary(LAPACK_SYEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
