#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRRFS_LABEL "pctrrfs"
#define SCALAPACK_TRRFS_TYPE float _Complex
#define SCALAPACK_TRRFS_WORK_TYPE float _Complex
#define SCALAPACK_TRRFS_AUX_TYPE float
#define SCALAPACK_TRRFS_ERR_TYPE float
#define SCALAPACK_TRRFS_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_TRRFS_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                            \
        char real_label[128];                                                                                       \
        char imag_label[128];                                                                                       \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                             \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                             \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, real_label);                                      \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, imag_label);                                      \
    } while (0)
#define SCALAPACK_TRRFS_ASSERT_ERR(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-5, (label))
#define SCALAPACK_TRRFS_CALL(...) pctrrfs_(__VA_ARGS__)

#include "scalapack_trrfs_test_template.h"
