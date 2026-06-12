extern int cblas_dgemm_pack_get_size(int identifier, int m, int n, int k);

#define CBLAS_GEMM_PACK_GET_SIZE_FN cblas_dgemm_pack_get_size
#define CBLAS_GEMM_PACK_GET_SIZE_LABEL "cblas_dgemm_pack_get_size"
#define CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE ((int) sizeof(double))

#include "cblas_gemm_pack_get_size_test_template.h"
