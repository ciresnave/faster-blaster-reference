#include <stdio.h>
#include <stdlib.h>
#include "test_common.h"

void test_missing_operations(void) {
    TEST_SUITE("Missing Operations");
    TEST_CASE("caxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "caxpby is unimplemented");
    }
    TEST_CASE("caxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "caxpy_batch is unimplemented");
    }
    TEST_CASE("caxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "caxpy_batch_strided is unimplemented");
    }
    TEST_CASE("cbdsdc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cbdsdc is unimplemented");
    }
    TEST_CASE("cbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cbdsqr is unimplemented");
    }
    TEST_CASE("cblas_caxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_caxpby is unimplemented");
    }
    TEST_CASE("cblas_caxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_caxpy_batch is unimplemented");
    }
    TEST_CASE("cblas_caxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_caxpy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_ccopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ccopy_batch is unimplemented");
    }
    TEST_CASE("cblas_ccopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ccopy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cdgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_cdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_cgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_cgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_cgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_cgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_cgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemmt is unimplemented");
    }
    TEST_CASE("cblas_cgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_cgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_csymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_csymm_batch is unimplemented");
    }
    TEST_CASE("cblas_csyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_csyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_csyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_csyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_ctrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ctrsm_batch is unimplemented");
    }
    TEST_CASE("cblas_ctrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ctrsm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_daxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_daxpby is unimplemented");
    }
    TEST_CASE("cblas_daxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_daxpy_batch is unimplemented");
    }
    TEST_CASE("cblas_daxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_daxpy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dcopy_batch is unimplemented");
    }
    TEST_CASE("cblas_dcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dcopy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_ddgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ddgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_ddgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ddgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_dgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_dgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_dgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_dgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_dgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemmt is unimplemented");
    }
    TEST_CASE("cblas_dgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_dgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dsymm_batch is unimplemented");
    }
    TEST_CASE("cblas_dsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dsyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_dsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dsyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_dtrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dtrsm_batch is unimplemented");
    }
    TEST_CASE("cblas_dtrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dtrsm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_gemm_bf16bf16f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_bf16bf16f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_e4m3e4m3f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_e4m3e4m3f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_e5m2e5m2f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_e5m2e5m2f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_f16f16f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_f16f16f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_s8s8s32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_s8s8s32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_s8u8s32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_s8u8s32 is unimplemented");
    }
    TEST_CASE("cblas_saxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_saxpby is unimplemented");
    }
    TEST_CASE("cblas_saxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_saxpy_batch is unimplemented");
    }
    TEST_CASE("cblas_saxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_saxpy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_scopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_scopy_batch is unimplemented");
    }
    TEST_CASE("cblas_scopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_scopy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sdgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_sdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_sgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_sgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_sgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_sgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_sgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemmt is unimplemented");
    }
    TEST_CASE("cblas_sgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_sgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_ssymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ssymm_batch is unimplemented");
    }
    TEST_CASE("cblas_ssyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ssyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_ssyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ssyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_strsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_strsm_batch is unimplemented");
    }
    TEST_CASE("cblas_strsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_strsm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zaxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zaxpby is unimplemented");
    }
    TEST_CASE("cblas_zaxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zaxpy_batch is unimplemented");
    }
    TEST_CASE("cblas_zaxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zaxpy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zcopy_batch is unimplemented");
    }
    TEST_CASE("cblas_zcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zcopy_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zdgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_zdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_zgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_zgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_zgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_zgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_zgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemmt is unimplemented");
    }
    TEST_CASE("cblas_zgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_zgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zsymm_batch is unimplemented");
    }
    TEST_CASE("cblas_zsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zsyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_zsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zsyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_ztrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ztrsm_batch is unimplemented");
    }
    TEST_CASE("cblas_ztrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ztrsm_batch_strided is unimplemented");
    }
    TEST_CASE("ccopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ccopy_batch is unimplemented");
    }
    TEST_CASE("ccopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ccopy_batch_strided is unimplemented");
    }
    TEST_CASE("cdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cdgmm_batch is unimplemented");
    }
    TEST_CASE("cdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cgbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbcon is unimplemented");
    }
    TEST_CASE("cgbequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbequ is unimplemented");
    }
    TEST_CASE("cgbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbmv is unimplemented");
    }
    TEST_CASE("cgbmvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbmvx is unimplemented");
    }
    TEST_CASE("cgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbrfs is unimplemented");
    }
    TEST_CASE("cgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbsv is unimplemented");
    }
    TEST_CASE("cgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbsvx is unimplemented");
    }
    TEST_CASE("cgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbtrf is unimplemented");
    }
    TEST_CASE("cgebak (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgebak is unimplemented");
    }
    TEST_CASE("cgebal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgebal is unimplemented");
    }
    TEST_CASE("cgebd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgebd2 is unimplemented");
    }
    TEST_CASE("cgeequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeequ is unimplemented");
    }
    TEST_CASE("cgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgees is unimplemented");
    }
    TEST_CASE("cgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeesx is unimplemented");
    }
    TEST_CASE("cgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeevx is unimplemented");
    }
    TEST_CASE("cgehd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgehd2 is unimplemented");
    }
    TEST_CASE("cgelq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelq2 is unimplemented");
    }
    TEST_CASE("cgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgels is unimplemented");
    }
    TEST_CASE("cgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelsd is unimplemented");
    }
    TEST_CASE("cgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelss is unimplemented");
    }
    TEST_CASE("cgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelsy is unimplemented");
    }
    TEST_CASE("cgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm3m_batch is unimplemented");
    }
    TEST_CASE("cgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_compute is unimplemented");
    }
    TEST_CASE("cgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_pack is unimplemented");
    }
    TEST_CASE("cgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_ptr is unimplemented");
    }
    TEST_CASE("cgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemmt is unimplemented");
    }
    TEST_CASE("cgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemv_batch is unimplemented");
    }
    TEST_CASE("cgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cgeql2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeql2 is unimplemented");
    }
    TEST_CASE("cgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeqlf is unimplemented");
    }
    TEST_CASE("cgeqp3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeqp3 is unimplemented");
    }
    TEST_CASE("cgeqpf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeqpf is unimplemented");
    }
    TEST_CASE("cgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgerfs is unimplemented");
    }
    TEST_CASE("cgerq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgerq2 is unimplemented");
    }
    TEST_CASE("cgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgerqf is unimplemented");
    }
    TEST_CASE("cgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgesv is unimplemented");
    }
    TEST_CASE("cgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgesvx is unimplemented");
    }
    TEST_CASE("cgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgesvxx is unimplemented");
    }
    TEST_CASE("cgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgges is unimplemented");
    }
    TEST_CASE("cggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggesx is unimplemented");
    }
    TEST_CASE("cggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggev is unimplemented");
    }
    TEST_CASE("cggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggevx is unimplemented");
    }
    TEST_CASE("cggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggglm is unimplemented");
    }
    TEST_CASE("cgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgghrd is unimplemented");
    }
    TEST_CASE("cgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgglse is unimplemented");
    }
    TEST_CASE("cggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggsvd is unimplemented");
    }
    TEST_CASE("cgtcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgtcon is unimplemented");
    }
    TEST_CASE("cgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgtrfs is unimplemented");
    }
    TEST_CASE("cgtsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgtsv is unimplemented");
    }
    TEST_CASE("cgtsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgtsvx is unimplemented");
    }
    TEST_CASE("chbev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbev is unimplemented");
    }
    TEST_CASE("chbevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbevd is unimplemented");
    }
    TEST_CASE("chbevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbevx is unimplemented");
    }
    TEST_CASE("chbgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbgv is unimplemented");
    }
    TEST_CASE("chbgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbgvd is unimplemented");
    }
    TEST_CASE("chbgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbgvx is unimplemented");
    }
    TEST_CASE("chbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chbtrf is unimplemented");
    }
    TEST_CASE("cheevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cheevd is unimplemented");
    }
    TEST_CASE("cheevr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cheevr is unimplemented");
    }
    TEST_CASE("cheevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cheevx is unimplemented");
    }
    TEST_CASE("chegst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chegst is unimplemented");
    }
    TEST_CASE("chegvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chegvd is unimplemented");
    }
    TEST_CASE("chegvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chegvx is unimplemented");
    }
    TEST_CASE("cherfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cherfs is unimplemented");
    }
    TEST_CASE("chesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chesv is unimplemented");
    }
    TEST_CASE("chesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chesvx is unimplemented");
    }
    TEST_CASE("chesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chesvxx is unimplemented");
    }
    TEST_CASE("chetrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chetrf_rook is unimplemented");
    }
    TEST_CASE("chgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chgeqz is unimplemented");
    }
    TEST_CASE("chpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpcon is unimplemented");
    }
    TEST_CASE("chpev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpev is unimplemented");
    }
    TEST_CASE("chpevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpevd is unimplemented");
    }
    TEST_CASE("chpevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpevx is unimplemented");
    }
    TEST_CASE("chpgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpgv is unimplemented");
    }
    TEST_CASE("chpgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpgvd is unimplemented");
    }
    TEST_CASE("chpgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpgvx is unimplemented");
    }
    TEST_CASE("chpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpmv is unimplemented");
    }
    TEST_CASE("chpr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpr is unimplemented");
    }
    TEST_CASE("chpr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpr2 is unimplemented");
    }
    TEST_CASE("chprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chprfs is unimplemented");
    }
    TEST_CASE("chpsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpsv is unimplemented");
    }
    TEST_CASE("chptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chptrf is unimplemented");
    }
    TEST_CASE("chptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chptri is unimplemented");
    }
    TEST_CASE("chptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chptrs is unimplemented");
    }
    TEST_CASE("chseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chseqr is unimplemented");
    }
    TEST_CASE("cimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cimatcopy is unimplemented");
    }
    TEST_CASE("cimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cimatcopy_batch is unimplemented");
    }
    TEST_CASE("cimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("cla_gbamv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cla_gbamv is unimplemented");
    }
    TEST_CASE("clabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clabrd is unimplemented");
    }
    TEST_CASE("clacgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clacgv is unimplemented");
    }
    TEST_CASE("clacon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clacon is unimplemented");
    }
    TEST_CASE("clacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clacpy is unimplemented");
    }
    TEST_CASE("clacrm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clacrm is unimplemented");
    }
    TEST_CASE("clacrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clacrt is unimplemented");
    }
    TEST_CASE("claein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claein is unimplemented");
    }
    TEST_CASE("claesy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claesy is unimplemented");
    }
    TEST_CASE("claexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claexc is unimplemented");
    }
    TEST_CASE("clags2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clags2 is unimplemented");
    }
    TEST_CASE("clagtf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clagtf is unimplemented");
    }
    TEST_CASE("clagtm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clagtm is unimplemented");
    }
    TEST_CASE("clagts (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clagts is unimplemented");
    }
    TEST_CASE("clagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clagv2 is unimplemented");
    }
    TEST_CASE("clahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clahqr is unimplemented");
    }
    TEST_CASE("clahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clahrd is unimplemented");
    }
    TEST_CASE("claic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claic1 is unimplemented");
    }
    TEST_CASE("clangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clangb is unimplemented");
    }
    TEST_CASE("clange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clange is unimplemented");
    }
    TEST_CASE("clangt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clangt is unimplemented");
    }
    TEST_CASE("clanhb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clanhb is unimplemented");
    }
    TEST_CASE("clanhe (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clanhe is unimplemented");
    }
    TEST_CASE("clanhp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clanhp is unimplemented");
    }
    TEST_CASE("clanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clanhs is unimplemented");
    }
    TEST_CASE("clansb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clansb is unimplemented");
    }
    TEST_CASE("clansp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clansp is unimplemented");
    }
    TEST_CASE("clansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clansy is unimplemented");
    }
    TEST_CASE("clantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clantb is unimplemented");
    }
    TEST_CASE("clantp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clantp is unimplemented");
    }
    TEST_CASE("clantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clantr is unimplemented");
    }
    TEST_CASE("clapmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clapmt is unimplemented");
    }
    TEST_CASE("claqgb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqgb is unimplemented");
    }
    TEST_CASE("claqge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqge is unimplemented");
    }
    TEST_CASE("claqhe (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqhe is unimplemented");
    }
    TEST_CASE("claqhp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqhp is unimplemented");
    }
    TEST_CASE("claqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqp2 is unimplemented");
    }
    TEST_CASE("claqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqps is unimplemented");
    }
    TEST_CASE("claqsb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqsb is unimplemented");
    }
    TEST_CASE("claqsp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqsp is unimplemented");
    }
    TEST_CASE("claqsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqsy is unimplemented");
    }
    TEST_CASE("clarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarf is unimplemented");
    }
    TEST_CASE("clarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarfb is unimplemented");
    }
    TEST_CASE("clarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarfg is unimplemented");
    }
    TEST_CASE("clarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarft is unimplemented");
    }
    TEST_CASE("clarfx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarfx is unimplemented");
    }
    TEST_CASE("clargv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clargv is unimplemented");
    }
    TEST_CASE("clarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarnv is unimplemented");
    }
    TEST_CASE("clartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clartg is unimplemented");
    }
    TEST_CASE("clartv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clartv is unimplemented");
    }
    TEST_CASE("clarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarz is unimplemented");
    }
    TEST_CASE("clarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarzb is unimplemented");
    }
    TEST_CASE("clarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarzt is unimplemented");
    }
    TEST_CASE("clascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clascl is unimplemented");
    }
    TEST_CASE("claset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claset is unimplemented");
    }
    TEST_CASE("classq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "classq is unimplemented");
    }
    TEST_CASE("claswp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claswp is unimplemented");
    }
    TEST_CASE("clatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatbs is unimplemented");
    }
    TEST_CASE("clatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatdf is unimplemented");
    }
    TEST_CASE("clatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatps is unimplemented");
    }
    TEST_CASE("clatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatrd is unimplemented");
    }
    TEST_CASE("clatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatrs is unimplemented");
    }
    TEST_CASE("clatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatrz is unimplemented");
    }
    TEST_CASE("clauu2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clauu2 is unimplemented");
    }
    TEST_CASE("clauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clauum is unimplemented");
    }
    TEST_CASE("cnrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cnrm2 is unimplemented");
    }
    TEST_CASE("comatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatadd is unimplemented");
    }
    TEST_CASE("comatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy is unimplemented");
    }
    TEST_CASE("comatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy2 is unimplemented");
    }
    TEST_CASE("comatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy_batch is unimplemented");
    }
    TEST_CASE("comatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("cpbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbcon is unimplemented");
    }
    TEST_CASE("cpbequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbequ is unimplemented");
    }
    TEST_CASE("cpbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbrfs is unimplemented");
    }
    TEST_CASE("cpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbsv is unimplemented");
    }
    TEST_CASE("cpbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbsvx is unimplemented");
    }
    TEST_CASE("cpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpoequ is unimplemented");
    }
    TEST_CASE("cporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cporfs is unimplemented");
    }
    TEST_CASE("cposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cposv is unimplemented");
    }
    TEST_CASE("cposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cposvx is unimplemented");
    }
    TEST_CASE("cposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cposvxx is unimplemented");
    }
    TEST_CASE("cppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppcon is unimplemented");
    }
    TEST_CASE("cppequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppequ is unimplemented");
    }
    TEST_CASE("cpprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpprfs is unimplemented");
    }
    TEST_CASE("cppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppsv is unimplemented");
    }
    TEST_CASE("cppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppsvx is unimplemented");
    }
    TEST_CASE("cpptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpptri is unimplemented");
    }
    TEST_CASE("cptcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cptcon is unimplemented");
    }
    TEST_CASE("cptrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cptrfs is unimplemented");
    }
    TEST_CASE("cptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cptsv is unimplemented");
    }
    TEST_CASE("cptsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cptsvx is unimplemented");
    }
    TEST_CASE("crot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "crot is unimplemented");
    }
    TEST_CASE("csbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csbmv is unimplemented");
    }
    TEST_CASE("cspcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspcon is unimplemented");
    }
    TEST_CASE("cspmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspmv is unimplemented");
    }
    TEST_CASE("cspr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspr is unimplemented");
    }
    TEST_CASE("cspr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspr2 is unimplemented");
    }
    TEST_CASE("csprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csprfs is unimplemented");
    }
    TEST_CASE("cspsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspsv is unimplemented");
    }
    TEST_CASE("csptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csptrf is unimplemented");
    }
    TEST_CASE("csptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csptri is unimplemented");
    }
    TEST_CASE("csptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csptrs is unimplemented");
    }
    TEST_CASE("csrscl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csrscl is unimplemented");
    }
    TEST_CASE("csscal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csscal is unimplemented");
    }
    TEST_CASE("cstedc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cstedc is unimplemented");
    }
    TEST_CASE("cstegr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cstegr is unimplemented");
    }
    TEST_CASE("cstein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cstein is unimplemented");
    }
    TEST_CASE("csteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csteqr is unimplemented");
    }
    TEST_CASE("csygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csygst is unimplemented");
    }
    TEST_CASE("csygv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csygv is unimplemented");
    }
    TEST_CASE("csygvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csygvd is unimplemented");
    }
    TEST_CASE("csygvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csygvx is unimplemented");
    }
    TEST_CASE("csymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csymm_batch is unimplemented");
    }
    TEST_CASE("csymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csymv is unimplemented");
    }
    TEST_CASE("csyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csyr2k_batch is unimplemented");
    }
    TEST_CASE("csyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csyrfs is unimplemented");
    }
    TEST_CASE("csyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csyrk_batch is unimplemented");
    }
    TEST_CASE("csysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csysv is unimplemented");
    }
    TEST_CASE("csysvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csysvx is unimplemented");
    }
    TEST_CASE("csysvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csysvxx is unimplemented");
    }
    TEST_CASE("csytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csytrd is unimplemented");
    }
    TEST_CASE("csytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csytrf_rook is unimplemented");
    }
    TEST_CASE("csytri2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csytri2 is unimplemented");
    }
    TEST_CASE("ctbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctbcon is unimplemented");
    }
    TEST_CASE("ctbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctbrfs is unimplemented");
    }
    TEST_CASE("ctbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctbtrs is unimplemented");
    }
    TEST_CASE("ctgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgevc is unimplemented");
    }
    TEST_CASE("ctgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgex2 is unimplemented");
    }
    TEST_CASE("ctgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgexc is unimplemented");
    }
    TEST_CASE("ctgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsen is unimplemented");
    }
    TEST_CASE("ctgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsja is unimplemented");
    }
    TEST_CASE("ctgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsna is unimplemented");
    }
    TEST_CASE("ctgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsy2 is unimplemented");
    }
    TEST_CASE("ctgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsyl is unimplemented");
    }
    TEST_CASE("ctpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctpcon is unimplemented");
    }
    TEST_CASE("ctprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctprfs is unimplemented");
    }
    TEST_CASE("ctptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctptri is unimplemented");
    }
    TEST_CASE("ctptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctptrs is unimplemented");
    }
    TEST_CASE("ctrevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrevc is unimplemented");
    }
    TEST_CASE("ctrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrrfs is unimplemented");
    }
    TEST_CASE("ctrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrsm_batch is unimplemented");
    }
    TEST_CASE("ctrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrsm_batch_strided is unimplemented");
    }
    TEST_CASE("ctzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctzrzf is unimplemented");
    }
    TEST_CASE("cung2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cung2l is unimplemented");
    }
    TEST_CASE("cungbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungbr is unimplemented");
    }
    TEST_CASE("cunghr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunghr is unimplemented");
    }
    TEST_CASE("cungl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungl2 is unimplemented");
    }
    TEST_CASE("cunglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunglq is unimplemented");
    }
    TEST_CASE("cungql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungql is unimplemented");
    }
    TEST_CASE("cungr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungr2 is unimplemented");
    }
    TEST_CASE("cungrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungrq is unimplemented");
    }
    TEST_CASE("cungtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungtr is unimplemented");
    }
    TEST_CASE("cunmbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmbr is unimplemented");
    }
    TEST_CASE("cunmhr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmhr is unimplemented");
    }
    TEST_CASE("cunmlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmlq is unimplemented");
    }
    TEST_CASE("cunmql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmql is unimplemented");
    }
    TEST_CASE("cunmr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmr3 is unimplemented");
    }
    TEST_CASE("cunmrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmrq is unimplemented");
    }
    TEST_CASE("cunmrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmrz is unimplemented");
    }
    TEST_CASE("daxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "daxpby is unimplemented");
    }
    TEST_CASE("daxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "daxpy_batch is unimplemented");
    }
    TEST_CASE("daxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "daxpy_batch_strided is unimplemented");
    }
    TEST_CASE("dbdsdc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dbdsdc is unimplemented");
    }
    TEST_CASE("dbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dbdsqr is unimplemented");
    }
    TEST_CASE("dbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dbmv is unimplemented");
    }
    TEST_CASE("dcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dcopy_batch is unimplemented");
    }
    TEST_CASE("dcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dcopy_batch_strided is unimplemented");
    }
    TEST_CASE("ddgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ddgmm_batch is unimplemented");
    }
    TEST_CASE("ddgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ddgmm_batch_strided is unimplemented");
    }
    TEST_CASE("dgbmvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbmvx is unimplemented");
    }
    TEST_CASE("dgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbrfs is unimplemented");
    }
    TEST_CASE("dgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbsv is unimplemented");
    }
    TEST_CASE("dgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbsvx is unimplemented");
    }
    TEST_CASE("dgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbtrf is unimplemented");
    }
    TEST_CASE("dgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbtrs is unimplemented");
    }
    TEST_CASE("dgebak (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgebak is unimplemented");
    }
    TEST_CASE("dgebal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgebal is unimplemented");
    }
    TEST_CASE("dgebd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgebd2 is unimplemented");
    }
    TEST_CASE("dgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgees is unimplemented");
    }
    TEST_CASE("dgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeesx is unimplemented");
    }
    TEST_CASE("dgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeevx is unimplemented");
    }
    TEST_CASE("dgehd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgehd2 is unimplemented");
    }
    TEST_CASE("dgelq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelq2 is unimplemented");
    }
    TEST_CASE("dgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgels is unimplemented");
    }
    TEST_CASE("dgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelsd is unimplemented");
    }
    TEST_CASE("dgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelss is unimplemented");
    }
    TEST_CASE("dgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelsy is unimplemented");
    }
    TEST_CASE("dgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm3m_batch is unimplemented");
    }
    TEST_CASE("dgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("dgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_compute is unimplemented");
    }
    TEST_CASE("dgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_pack is unimplemented");
    }
    TEST_CASE("dgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("dgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_ptr is unimplemented");
    }
    TEST_CASE("dgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemmt is unimplemented");
    }
    TEST_CASE("dgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemv_batch is unimplemented");
    }
    TEST_CASE("dgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemv_batch_strided is unimplemented");
    }
    TEST_CASE("dgeql2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeql2 is unimplemented");
    }
    TEST_CASE("dgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeqlf is unimplemented");
    }
    TEST_CASE("dgeqp3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeqp3 is unimplemented");
    }
    TEST_CASE("dgeqpf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeqpf is unimplemented");
    }
    TEST_CASE("dgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgerfs is unimplemented");
    }
    TEST_CASE("dgerq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgerq2 is unimplemented");
    }
    TEST_CASE("dgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgerqf is unimplemented");
    }
    TEST_CASE("dgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgesv is unimplemented");
    }
    TEST_CASE("dgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgesvx is unimplemented");
    }
    TEST_CASE("dgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgesvxx is unimplemented");
    }
    TEST_CASE("dgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgges is unimplemented");
    }
    TEST_CASE("dggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggesx is unimplemented");
    }
    TEST_CASE("dggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggev is unimplemented");
    }
    TEST_CASE("dggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggevx is unimplemented");
    }
    TEST_CASE("dggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggglm is unimplemented");
    }
    TEST_CASE("dgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgghrd is unimplemented");
    }
    TEST_CASE("dgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgglse is unimplemented");
    }
    TEST_CASE("dggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggsvd is unimplemented");
    }
    TEST_CASE("dgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgtrfs is unimplemented");
    }
    TEST_CASE("dgtsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgtsv is unimplemented");
    }
    TEST_CASE("dgtsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgtsvx is unimplemented");
    }
    TEST_CASE("dhbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhbmv is unimplemented");
    }
    TEST_CASE("dher (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dher is unimplemented");
    }
    TEST_CASE("dher2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dher2 is unimplemented");
    }
    TEST_CASE("dhetd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhetd2 is unimplemented");
    }
    TEST_CASE("dhgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhgeqz is unimplemented");
    }
    TEST_CASE("dhpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhpmv is unimplemented");
    }
    TEST_CASE("dhseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhseqr is unimplemented");
    }
    TEST_CASE("dimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dimatcopy is unimplemented");
    }
    TEST_CASE("dimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dimatcopy_batch is unimplemented");
    }
    TEST_CASE("dimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("dla_gbamv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dla_gbamv is unimplemented");
    }
    TEST_CASE("dlabad (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlabad is unimplemented");
    }
    TEST_CASE("dlabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlabrd is unimplemented");
    }
    TEST_CASE("dlacon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlacon is unimplemented");
    }
    TEST_CASE("dlacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlacpy is unimplemented");
    }
    TEST_CASE("dladiv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dladiv is unimplemented");
    }
    TEST_CASE("dlaebz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaebz is unimplemented");
    }
    TEST_CASE("dlaed0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed0 is unimplemented");
    }
    TEST_CASE("dlaed1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed1 is unimplemented");
    }
    TEST_CASE("dlaed2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed2 is unimplemented");
    }
    TEST_CASE("dlaed3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed3 is unimplemented");
    }
    TEST_CASE("dlaed4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed4 is unimplemented");
    }
    TEST_CASE("dlaed5 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed5 is unimplemented");
    }
    TEST_CASE("dlaed6 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed6 is unimplemented");
    }
    TEST_CASE("dlaed7 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed7 is unimplemented");
    }
    TEST_CASE("dlaed8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed8 is unimplemented");
    }
    TEST_CASE("dlaed9 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaed9 is unimplemented");
    }
    TEST_CASE("dlaeda (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaeda is unimplemented");
    }
    TEST_CASE("dlaein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaein is unimplemented");
    }
    TEST_CASE("dlaev2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaev2 is unimplemented");
    }
    TEST_CASE("dlaexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaexc is unimplemented");
    }
    TEST_CASE("dlags2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlags2 is unimplemented");
    }
    TEST_CASE("dlagtf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlagtf is unimplemented");
    }
    TEST_CASE("dlagtm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlagtm is unimplemented");
    }
    TEST_CASE("dlagts (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlagts is unimplemented");
    }
    TEST_CASE("dlagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlagv2 is unimplemented");
    }
    TEST_CASE("dlahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlahqr is unimplemented");
    }
    TEST_CASE("dlahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlahrd is unimplemented");
    }
    TEST_CASE("dlaic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaic1 is unimplemented");
    }
    TEST_CASE("dlaln2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaln2 is unimplemented");
    }
    TEST_CASE("dlamch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlamch is unimplemented");
    }
    TEST_CASE("dlangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlangb is unimplemented");
    }
    TEST_CASE("dlange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlange is unimplemented");
    }
    TEST_CASE("dlangt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlangt is unimplemented");
    }
    TEST_CASE("dlanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlanhs is unimplemented");
    }
    TEST_CASE("dlansb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlansb is unimplemented");
    }
    TEST_CASE("dlansp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlansp is unimplemented");
    }
    TEST_CASE("dlanst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlanst is unimplemented");
    }
    TEST_CASE("dlansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlansy is unimplemented");
    }
    TEST_CASE("dlantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlantb is unimplemented");
    }
    TEST_CASE("dlantp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlantp is unimplemented");
    }
    TEST_CASE("dlantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlantr is unimplemented");
    }
    TEST_CASE("dlapmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlapmt is unimplemented");
    }
    TEST_CASE("dlapy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlapy2 is unimplemented");
    }
    TEST_CASE("dlapy3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlapy3 is unimplemented");
    }
    TEST_CASE("dlaqgb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqgb is unimplemented");
    }
    TEST_CASE("dlaqge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqge is unimplemented");
    }
    TEST_CASE("dlaqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqp2 is unimplemented");
    }
    TEST_CASE("dlaqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqps is unimplemented");
    }
    TEST_CASE("dlaqr0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqr0 is unimplemented");
    }
    TEST_CASE("dlaqr1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqr1 is unimplemented");
    }
    TEST_CASE("dlaqr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqr2 is unimplemented");
    }
    TEST_CASE("dlaqsb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqsb is unimplemented");
    }
    TEST_CASE("dlaqsp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqsp is unimplemented");
    }
    TEST_CASE("dlaqsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqsy is unimplemented");
    }
    TEST_CASE("dlar1v (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlar1v is unimplemented");
    }
    TEST_CASE("dlar2v (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlar2v is unimplemented");
    }
    TEST_CASE("dlarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarf is unimplemented");
    }
    TEST_CASE("dlarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarfb is unimplemented");
    }
    TEST_CASE("dlarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarfg is unimplemented");
    }
    TEST_CASE("dlarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarft is unimplemented");
    }
    TEST_CASE("dlarfx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarfx is unimplemented");
    }
    TEST_CASE("dlarge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarge is unimplemented");
    }
    TEST_CASE("dlarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarnv is unimplemented");
    }
    TEST_CASE("dlarra (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarra is unimplemented");
    }
    TEST_CASE("dlarrb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrb is unimplemented");
    }
    TEST_CASE("dlarrc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrc is unimplemented");
    }
    TEST_CASE("dlarrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrd is unimplemented");
    }
    TEST_CASE("dlarre (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarre is unimplemented");
    }
    TEST_CASE("dlarrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrf is unimplemented");
    }
    TEST_CASE("dlarrj (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrj is unimplemented");
    }
    TEST_CASE("dlarrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrk is unimplemented");
    }
    TEST_CASE("dlarrr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrr is unimplemented");
    }
    TEST_CASE("dlarrv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarrv is unimplemented");
    }
    TEST_CASE("dlartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlartg is unimplemented");
    }
    TEST_CASE("dlartv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlartv is unimplemented");
    }
    TEST_CASE("dlarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarz is unimplemented");
    }
    TEST_CASE("dlarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarzb is unimplemented");
    }
    TEST_CASE("dlarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarzt is unimplemented");
    }
    TEST_CASE("dlas2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlas2 is unimplemented");
    }
    TEST_CASE("dlascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlascl is unimplemented");
    }
    TEST_CASE("dlasd0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd0 is unimplemented");
    }
    TEST_CASE("dlasd1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd1 is unimplemented");
    }
    TEST_CASE("dlasd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd2 is unimplemented");
    }
    TEST_CASE("dlasd3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd3 is unimplemented");
    }
    TEST_CASE("dlasd4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd4 is unimplemented");
    }
    TEST_CASE("dlasd5 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd5 is unimplemented");
    }
    TEST_CASE("dlasd6 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd6 is unimplemented");
    }
    TEST_CASE("dlasd7 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd7 is unimplemented");
    }
    TEST_CASE("dlasd8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasd8 is unimplemented");
    }
    TEST_CASE("dlasda (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasda is unimplemented");
    }
    TEST_CASE("dlasdq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasdq is unimplemented");
    }
    TEST_CASE("dlasdt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasdt is unimplemented");
    }
    TEST_CASE("dlaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaset is unimplemented");
    }
    TEST_CASE("dlasq1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasq1 is unimplemented");
    }
    TEST_CASE("dlasq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasq2 is unimplemented");
    }
    TEST_CASE("dlasq3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasq3 is unimplemented");
    }
    TEST_CASE("dlasq4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasq4 is unimplemented");
    }
    TEST_CASE("dlasq5 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasq5 is unimplemented");
    }
    TEST_CASE("dlasq6 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasq6 is unimplemented");
    }
    TEST_CASE("dlasr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasr is unimplemented");
    }
    TEST_CASE("dlasrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasrt is unimplemented");
    }
    TEST_CASE("dlassq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlassq is unimplemented");
    }
    TEST_CASE("dlasv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasv2 is unimplemented");
    }
    TEST_CASE("dlaswp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaswp is unimplemented");
    }
    TEST_CASE("dlatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatbs is unimplemented");
    }
    TEST_CASE("dlatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatdf is unimplemented");
    }
    TEST_CASE("dlatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatps is unimplemented");
    }
    TEST_CASE("dlatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatrd is unimplemented");
    }
    TEST_CASE("dlatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatrs is unimplemented");
    }
    TEST_CASE("dlatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatrz is unimplemented");
    }
    TEST_CASE("dlauu2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlauu2 is unimplemented");
    }
    TEST_CASE("dlauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlauum is unimplemented");
    }
    TEST_CASE("domatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatadd is unimplemented");
    }
    TEST_CASE("domatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy is unimplemented");
    }
    TEST_CASE("domatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy2 is unimplemented");
    }
    TEST_CASE("domatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy_batch is unimplemented");
    }
    TEST_CASE("domatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("dorg2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorg2l is unimplemented");
    }
    TEST_CASE("dorgbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgbr is unimplemented");
    }
    TEST_CASE("dorghr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorghr is unimplemented");
    }
    TEST_CASE("dorgl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgl2 is unimplemented");
    }
    TEST_CASE("dorglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorglq is unimplemented");
    }
    TEST_CASE("dorgql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgql is unimplemented");
    }
    TEST_CASE("dorgr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgr2 is unimplemented");
    }
    TEST_CASE("dorgrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgrq is unimplemented");
    }
    TEST_CASE("dorgtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgtr is unimplemented");
    }
    TEST_CASE("dormbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormbr is unimplemented");
    }
    TEST_CASE("dormhr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormhr is unimplemented");
    }
    TEST_CASE("dormql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormql is unimplemented");
    }
    TEST_CASE("dormr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormr3 is unimplemented");
    }
    TEST_CASE("dormrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormrq is unimplemented");
    }
    TEST_CASE("dormrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormrz is unimplemented");
    }
    TEST_CASE("dpbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbrfs is unimplemented");
    }
    TEST_CASE("dpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbsv is unimplemented");
    }
    TEST_CASE("dpbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbsvx is unimplemented");
    }
    TEST_CASE("dpbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbtrs is unimplemented");
    }
    TEST_CASE("dporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dporfs is unimplemented");
    }
    TEST_CASE("dposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dposv is unimplemented");
    }
    TEST_CASE("dposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dposvx is unimplemented");
    }
    TEST_CASE("dposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dposvxx is unimplemented");
    }
    TEST_CASE("dppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dppcon is unimplemented");
    }
    TEST_CASE("dpprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpprfs is unimplemented");
    }
    TEST_CASE("dppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dppsv is unimplemented");
    }
    TEST_CASE("dppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dppsvx is unimplemented");
    }
    TEST_CASE("dpptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpptri is unimplemented");
    }
    TEST_CASE("dpptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpptrs is unimplemented");
    }
    TEST_CASE("dptrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dptrfs is unimplemented");
    }
    TEST_CASE("dptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dptsv is unimplemented");
    }
    TEST_CASE("dptsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dptsvx is unimplemented");
    }
    TEST_CASE("drotm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "drotm is unimplemented");
    }
    TEST_CASE("drotmg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "drotmg is unimplemented");
    }
    TEST_CASE("drscl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "drscl is unimplemented");
    }
    TEST_CASE("dsbev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbev is unimplemented");
    }
    TEST_CASE("dsbevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbevd is unimplemented");
    }
    TEST_CASE("dsbevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbevx is unimplemented");
    }
    TEST_CASE("dsbgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbgv is unimplemented");
    }
    TEST_CASE("dsbgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbgvd is unimplemented");
    }
    TEST_CASE("dsbgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbgvx is unimplemented");
    }
    TEST_CASE("dsbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbmv is unimplemented");
    }
    TEST_CASE("dsbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbtrf is unimplemented");
    }
    TEST_CASE("dsdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsdot is unimplemented");
    }
    TEST_CASE("dspcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspcon is unimplemented");
    }
    TEST_CASE("dspev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspev is unimplemented");
    }
    TEST_CASE("dspevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspevd is unimplemented");
    }
    TEST_CASE("dspevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspevx is unimplemented");
    }
    TEST_CASE("dspgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspgv is unimplemented");
    }
    TEST_CASE("dspgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspgvd is unimplemented");
    }
    TEST_CASE("dspgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspgvx is unimplemented");
    }
    TEST_CASE("dspmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspmv is unimplemented");
    }
    TEST_CASE("dspr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspr is unimplemented");
    }
    TEST_CASE("dspr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspr2 is unimplemented");
    }
    TEST_CASE("dsprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsprfs is unimplemented");
    }
    TEST_CASE("dspsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspsv is unimplemented");
    }
    TEST_CASE("dspsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspsvx is unimplemented");
    }
    TEST_CASE("dsptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsptrf is unimplemented");
    }
    TEST_CASE("dsptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsptri is unimplemented");
    }
    TEST_CASE("dsptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsptrs is unimplemented");
    }
    TEST_CASE("dstebz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstebz is unimplemented");
    }
    TEST_CASE("dstedc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstedc is unimplemented");
    }
    TEST_CASE("dstegr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstegr is unimplemented");
    }
    TEST_CASE("dstein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstein is unimplemented");
    }
    TEST_CASE("dsteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsteqr is unimplemented");
    }
    TEST_CASE("dsterf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsterf is unimplemented");
    }
    TEST_CASE("dstev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstev is unimplemented");
    }
    TEST_CASE("dstevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstevd is unimplemented");
    }
    TEST_CASE("dstevr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstevr is unimplemented");
    }
    TEST_CASE("dstevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstevx is unimplemented");
    }
    TEST_CASE("dsyevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyevd is unimplemented");
    }
    TEST_CASE("dsyevr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyevr is unimplemented");
    }
    TEST_CASE("dsyevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyevx is unimplemented");
    }
    TEST_CASE("dsygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsygst is unimplemented");
    }
    TEST_CASE("dsygvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsygvd is unimplemented");
    }
    TEST_CASE("dsygvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsygvx is unimplemented");
    }
    TEST_CASE("dsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsymm_batch is unimplemented");
    }
    TEST_CASE("dsyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyr2k is unimplemented");
    }
    TEST_CASE("dsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyr2k_batch is unimplemented");
    }
    TEST_CASE("dsyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyrfs is unimplemented");
    }
    TEST_CASE("dsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyrk_batch is unimplemented");
    }
    TEST_CASE("dsysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsysv is unimplemented");
    }
    TEST_CASE("dsysvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsysvx is unimplemented");
    }
    TEST_CASE("dsysvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsysvxx is unimplemented");
    }
    TEST_CASE("dsytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsytrf_rook is unimplemented");
    }
    TEST_CASE("dsytri2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsytri2 is unimplemented");
    }
    TEST_CASE("dtbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbmv is unimplemented");
    }
    TEST_CASE("dtbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbrfs is unimplemented");
    }
    TEST_CASE("dtbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbsv is unimplemented");
    }
    TEST_CASE("dtbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbtrs is unimplemented");
    }
    TEST_CASE("dtgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgevc is unimplemented");
    }
    TEST_CASE("dtgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgex2 is unimplemented");
    }
    TEST_CASE("dtgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgexc is unimplemented");
    }
    TEST_CASE("dtgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsen is unimplemented");
    }
    TEST_CASE("dtgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsja is unimplemented");
    }
    TEST_CASE("dtgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsna is unimplemented");
    }
    TEST_CASE("dtgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsy2 is unimplemented");
    }
    TEST_CASE("dtgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsyl is unimplemented");
    }
    TEST_CASE("dtpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtpmv is unimplemented");
    }
    TEST_CASE("dtprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtprfs is unimplemented");
    }
    TEST_CASE("dtpsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtpsv is unimplemented");
    }
    TEST_CASE("dtptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtptri is unimplemented");
    }
    TEST_CASE("dtptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtptrs is unimplemented");
    }
    TEST_CASE("dtrevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrevc is unimplemented");
    }
    TEST_CASE("dtrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrrfs is unimplemented");
    }
    TEST_CASE("dtrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrsm_batch is unimplemented");
    }
    TEST_CASE("dtrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrsm_batch_strided is unimplemented");
    }
    TEST_CASE("dtzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtzrzf is unimplemented");
    }
    TEST_CASE("dzsum1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dzsum1 is unimplemented");
    }
    TEST_CASE("fb_agglomerative_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_agglomerative_fit is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_bf16 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_fp32 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_int8 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_strided_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_strided_bf16 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_strided_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_strided_fp32 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_strided_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_strided_int8 is unimplemented");
    }
    TEST_CASE("fb_center_of_mass (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_center_of_mass is unimplemented");
    }
    TEST_CASE("fb_clebsch_gordan_coefficients (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_clebsch_gordan_coefficients is unimplemented");
    }
    TEST_CASE("fb_coulomb_direct_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_coulomb_direct_energy is unimplemented");
    }
    TEST_CASE("fb_coulomb_direct_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_coulomb_direct_forces is unimplemented");
    }
    TEST_CASE("fb_covariance_matrix_equivariant (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_covariance_matrix_equivariant is unimplemented");
    }
    TEST_CASE("fb_dbscan_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dbscan_fit is unimplemented");
    }
    TEST_CASE("fb_decision_tree_feature_importance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_feature_importance is unimplemented");
    }
    TEST_CASE("fb_decision_tree_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_fit is unimplemented");
    }
    TEST_CASE("fb_decision_tree_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_predict is unimplemented");
    }
    TEST_CASE("fb_dftd3_dispersion_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd3_dispersion_energy is unimplemented");
    }
    TEST_CASE("fb_dftd3_dispersion_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd3_dispersion_forces is unimplemented");
    }
    TEST_CASE("fb_dftd4_dispersion_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd4_dispersion_energy is unimplemented");
    }
    TEST_CASE("fb_dftd4_dispersion_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd4_dispersion_forces is unimplemented");
    }
    TEST_CASE("fb_dnn_adaptivepool (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_adaptivepool is unimplemented");
    }
    TEST_CASE("fb_dnn_avgpool_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_avgpool_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_avgpool_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_avgpool_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_batchnorm_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_batchnorm_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_batchnorm_forward_inference (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_batchnorm_forward_inference is unimplemented");
    }
    TEST_CASE("fb_dnn_batchnorm_forward_training (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_batchnorm_forward_training is unimplemented");
    }
    TEST_CASE("fb_dnn_conv2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv2d_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_conv3d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv3d_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_backward_bias (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_backward_bias is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_backward_data (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_backward_data is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_backward_filter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_backward_filter is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_batchnorm_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_batchnorm_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_bias_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_bias_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_depthwise (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_depthwise is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_dilated (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_dilated is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_find_algorithm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_find_algorithm is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_grouped (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_grouped is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_transposed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_transposed is unimplemented");
    }
    TEST_CASE("fb_dnn_dropout_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_dropout_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_dropout_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_dropout_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_elu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_elu is unimplemented");
    }
    TEST_CASE("fb_dnn_flash_attention_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_flash_attention_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_flash_attention_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_flash_attention_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_gelu is unimplemented");
    }
    TEST_CASE("fb_dnn_globalpool (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_globalpool is unimplemented");
    }
    TEST_CASE("fb_dnn_groupnorm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_groupnorm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_gru_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_gru_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_instancenorm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_instancenorm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_layernorm_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_layernorm_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_layernorm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_layernorm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_leaky_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_leaky_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_linear_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_linear_gelu is unimplemented");
    }
    TEST_CASE("fb_dnn_linear_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_linear_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_logsoftmax_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_logsoftmax_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_logsoftmax_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_logsoftmax_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_lstm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_lstm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_maxpool_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_maxpool_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_maxpool_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_maxpool_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_mish (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_mish is unimplemented");
    }
    TEST_CASE("fb_dnn_multi_head_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_multi_head_attention is unimplemented");
    }
    TEST_CASE("fb_dnn_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_relu_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_relu_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_residual_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_residual_block is unimplemented");
    }
    TEST_CASE("fb_dnn_rnn_backward_data (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_rnn_backward_data is unimplemented");
    }
    TEST_CASE("fb_dnn_rnn_backward_weights (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_rnn_backward_weights is unimplemented");
    }
    TEST_CASE("fb_dnn_rnn_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_rnn_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_scaled_dot_product_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_scaled_dot_product_attention is unimplemented");
    }
    TEST_CASE("fb_dnn_sigmoid (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_sigmoid is unimplemented");
    }
    TEST_CASE("fb_dnn_softmax_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_softmax_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_softmax_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_softmax_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_softplus (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_softplus is unimplemented");
    }
    TEST_CASE("fb_dnn_swish (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_swish is unimplemented");
    }
    TEST_CASE("fb_dnn_tanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_tanh is unimplemented");
    }
    TEST_CASE("fb_einsum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_einsum is unimplemented");
    }
    TEST_CASE("fb_elastic_net_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_elastic_net_fit is unimplemented");
    }
    TEST_CASE("fb_equivariant_mlp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_equivariant_mlp is unimplemented");
    }
    TEST_CASE("fb_equivariant_pooling (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_equivariant_pooling is unimplemented");
    }
    TEST_CASE("fb_ewald_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ewald_energy is unimplemented");
    }
    TEST_CASE("fb_ewald_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ewald_forces is unimplemented");
    }
    TEST_CASE("fb_feature_recursive_elimination (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_feature_recursive_elimination is unimplemented");
    }
    TEST_CASE("fb_feature_univariate_selection (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_feature_univariate_selection is unimplemented");
    }
    TEST_CASE("fb_feature_variance_threshold (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_feature_variance_threshold is unimplemented");
    }
    TEST_CASE("fb_fft_clear_callbacks (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_clear_callbacks is unimplemented");
    }
    TEST_CASE("fb_fft_commit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_commit is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_1d is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_2d is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_3d is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_many (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_many is unimplemented");
    }
    TEST_CASE("fb_fft_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_destroy is unimplemented");
    }
    TEST_CASE("fb_fft_estimate_workspace_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_estimate_workspace_1d is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_c2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_c2r (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_c2r is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_z2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_z2d is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_z2z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_z2z is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_c2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_d2z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_d2z is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_r2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_r2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_z2z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_z2z is unimplemented");
    }
    TEST_CASE("fb_fft_execute_multi_gpu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_multi_gpu is unimplemented");
    }
    TEST_CASE("fb_fft_execute_round_trip_d2z2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_round_trip_d2z2d is unimplemented");
    }
    TEST_CASE("fb_fft_execute_round_trip_r2c2r (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_round_trip_r2c2r is unimplemented");
    }
    TEST_CASE("fb_fft_free_distributed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_free_distributed is unimplemented");
    }
    TEST_CASE("fb_fft_get_backend_name (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_backend_name is unimplemented");
    }
    TEST_CASE("fb_fft_get_max_dimensions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_max_dimensions is unimplemented");
    }
    TEST_CASE("fb_fft_get_optimal_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_optimal_size is unimplemented");
    }
    TEST_CASE("fb_fft_get_supported_transforms (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_supported_transforms is unimplemented");
    }
    TEST_CASE("fb_fft_get_version (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_version is unimplemented");
    }
    TEST_CASE("fb_fft_get_workspace_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_workspace_size is unimplemented");
    }
    TEST_CASE("fb_fft_is_size_optimal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_is_size_optimal is unimplemented");
    }
    TEST_CASE("fb_fft_malloc_distributed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_malloc_distributed is unimplemented");
    }
    TEST_CASE("fb_fft_plan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan is unimplemented");
    }
    TEST_CASE("fb_fft_set_gpus (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_gpus is unimplemented");
    }
    TEST_CASE("fb_fft_set_load_callback (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_load_callback is unimplemented");
    }
    TEST_CASE("fb_fft_set_normalization (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_normalization is unimplemented");
    }
    TEST_CASE("fb_fft_set_parameter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_parameter is unimplemented");
    }
    TEST_CASE("fb_fft_set_placement (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_placement is unimplemented");
    }
    TEST_CASE("fb_fft_set_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_scale is unimplemented");
    }
    TEST_CASE("fb_fft_set_store_callback (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_store_callback is unimplemented");
    }
    TEST_CASE("fb_fft_set_stream (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_stream is unimplemented");
    }
    TEST_CASE("fb_fft_set_stride (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_stride is unimplemented");
    }
    TEST_CASE("fb_fft_wait_stream (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_wait_stream is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_gelu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_gelu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_gelu_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_gelu_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_int8 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_layernorm_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_layernorm_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_layernorm_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_layernorm_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_relu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_relu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_relu_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_relu_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_residual_relu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_residual_relu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_residual_relu_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_residual_relu_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_sigmoid_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_sigmoid_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_sigmoid_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_sigmoid_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_tanh_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_tanh_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_tanh_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_tanh_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_fp8_e4m3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fp8_e4m3 is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_bias_add (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_bias_add is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_gelu is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_relu is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_scale_act (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_scale_act is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_silu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_silu is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_swish (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_swish is unimplemented");
    }
    TEST_CASE("fb_gemm_int4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_int4 is unimplemented");
    }
    TEST_CASE("fb_gemm_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_unified is unimplemented");
    }
    TEST_CASE("fb_geometric_message_passing (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_geometric_message_passing is unimplemented");
    }
    TEST_CASE("fb_group_action (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_group_action is unimplemented");
    }
    TEST_CASE("fb_hierarchical_cut (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_hierarchical_cut is unimplemented");
    }
    TEST_CASE("fb_hierarchical_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_hierarchical_fit is unimplemented");
    }
    TEST_CASE("fb_impute_knn (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_impute_knn is unimplemented");
    }
    TEST_CASE("fb_impute_mean (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_impute_mean is unimplemented");
    }
    TEST_CASE("fb_impute_median (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_impute_median is unimplemented");
    }
    TEST_CASE("fb_irrep_tensor_product (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_irrep_tensor_product is unimplemented");
    }
    TEST_CASE("fb_kfold_split (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kfold_split is unimplemented");
    }
    TEST_CASE("fb_kmeans_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans_fit is unimplemented");
    }
    TEST_CASE("fb_kmeans_inertia (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans_inertia is unimplemented");
    }
    TEST_CASE("fb_kmeans_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans_predict is unimplemented");
    }
    TEST_CASE("fb_lasso_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lasso_regression_fit is unimplemented");
    }
    TEST_CASE("fb_linear_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression_fit is unimplemented");
    }
    TEST_CASE("fb_linear_regression_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression_predict is unimplemented");
    }
    TEST_CASE("fb_linear_regression_score (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression_score is unimplemented");
    }
    TEST_CASE("fb_logistic_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression_fit is unimplemented");
    }
    TEST_CASE("fb_logistic_regression_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression_predict is unimplemented");
    }
    TEST_CASE("fb_logistic_regression_predict_proba (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression_predict_proba is unimplemented");
    }
    TEST_CASE("fb_lpgemm_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_bf16 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_bf16_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_bf16_bf16 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_fp32 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_int8 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_int8_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_int8_fp32 is unimplemented");
    }
    TEST_CASE("fb_min_max_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_min_max_scale is unimplemented");
    }
    TEST_CASE("fb_nccl_allgather (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_allgather is unimplemented");
    }
    TEST_CASE("fb_nccl_allreduce (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_allreduce is unimplemented");
    }
    TEST_CASE("fb_nccl_alltoall (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_alltoall is unimplemented");
    }
    TEST_CASE("fb_nccl_broadcast (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_broadcast is unimplemented");
    }
    TEST_CASE("fb_nccl_comm_split (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_comm_split is unimplemented");
    }
    TEST_CASE("fb_nccl_gather (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_gather is unimplemented");
    }
    TEST_CASE("fb_nccl_group_end (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_group_end is unimplemented");
    }
    TEST_CASE("fb_nccl_group_start (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_group_start is unimplemented");
    }
    TEST_CASE("fb_nccl_recv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_recv is unimplemented");
    }
    TEST_CASE("fb_nccl_reduce (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_reduce is unimplemented");
    }
    TEST_CASE("fb_nccl_reducescatter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_reducescatter is unimplemented");
    }
    TEST_CASE("fb_nccl_scatter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_scatter is unimplemented");
    }
    TEST_CASE("fb_nccl_send (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_send is unimplemented");
    }
    TEST_CASE("fb_neighbor_list_allpairs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_neighbor_list_allpairs is unimplemented");
    }
    TEST_CASE("fb_neighbor_list_celllist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_neighbor_list_celllist is unimplemented");
    }
    TEST_CASE("fb_neighbor_list_verlet (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_neighbor_list_verlet is unimplemented");
    }
    TEST_CASE("fb_normalize (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_normalize is unimplemented");
    }
    TEST_CASE("fb_normalize_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_normalize_unified is unimplemented");
    }
    TEST_CASE("fb_parity_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_parity_transform is unimplemented");
    }
    TEST_CASE("fb_pca_explained_variance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_explained_variance is unimplemented");
    }
    TEST_CASE("fb_pca_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_fit is unimplemented");
    }
    TEST_CASE("fb_pca_fit_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_fit_transform is unimplemented");
    }
    TEST_CASE("fb_pca_inverse_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_inverse_transform is unimplemented");
    }
    TEST_CASE("fb_pca_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_transform is unimplemented");
    }
    TEST_CASE("fb_permutation_equivariant_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_permutation_equivariant_attention is unimplemented");
    }
    TEST_CASE("fb_permutation_invariant_aggregation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_permutation_invariant_aggregation is unimplemented");
    }
    TEST_CASE("fb_pme_auto_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_auto_energy is unimplemented");
    }
    TEST_CASE("fb_pme_auto_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_auto_forces is unimplemented");
    }
    TEST_CASE("fb_pme_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_energy is unimplemented");
    }
    TEST_CASE("fb_pme_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_forces is unimplemented");
    }
    TEST_CASE("fb_prim_adjacent_difference (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_adjacent_difference is unimplemented");
    }
    TEST_CASE("fb_prim_copy_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_copy_if is unimplemented");
    }
    TEST_CASE("fb_prim_discontinuity (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_discontinuity is unimplemented");
    }
    TEST_CASE("fb_prim_exchange_block_to_striped (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_exchange_block_to_striped is unimplemented");
    }
    TEST_CASE("fb_prim_exchange_striped_to_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_exchange_striped_to_block is unimplemented");
    }
    TEST_CASE("fb_prim_gather (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_gather is unimplemented");
    }
    TEST_CASE("fb_prim_histogram_even (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_histogram_even is unimplemented");
    }
    TEST_CASE("fb_prim_histogram_range (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_histogram_range is unimplemented");
    }
    TEST_CASE("fb_prim_merge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_merge is unimplemented");
    }
    TEST_CASE("fb_prim_merge_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_merge_by_key is unimplemented");
    }
    TEST_CASE("fb_prim_merge_sort (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_merge_sort is unimplemented");
    }
    TEST_CASE("fb_prim_nth_element (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_nth_element is unimplemented");
    }
    TEST_CASE("fb_prim_partial_sort (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_partial_sort is unimplemented");
    }
    TEST_CASE("fb_prim_partition (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_partition is unimplemented");
    }
    TEST_CASE("fb_prim_partition_three_way (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_partition_three_way is unimplemented");
    }
    TEST_CASE("fb_prim_radix_sort (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_radix_sort is unimplemented");
    }
    TEST_CASE("fb_prim_reduce (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_block is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_by_key is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_device (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_device is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_warp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_warp is unimplemented");
    }
    TEST_CASE("fb_prim_scan_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scan_by_key is unimplemented");
    }
    TEST_CASE("fb_prim_scan_exclusive (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scan_exclusive is unimplemented");
    }
    TEST_CASE("fb_prim_scan_inclusive (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scan_inclusive is unimplemented");
    }
    TEST_CASE("fb_prim_scatter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scatter is unimplemented");
    }
    TEST_CASE("fb_prim_select_flagged (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_select_flagged is unimplemented");
    }
    TEST_CASE("fb_prim_select_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_select_if is unimplemented");
    }
    TEST_CASE("fb_prim_shuffle_rotate (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_rotate is unimplemented");
    }
    TEST_CASE("fb_prim_shuffle_up (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_up is unimplemented");
    }
    TEST_CASE("fb_prim_sort_keys (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_sort_keys is unimplemented");
    }
    TEST_CASE("fb_prim_sort_pairs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_sort_pairs is unimplemented");
    }
    TEST_CASE("fb_prim_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_transform is unimplemented");
    }
    TEST_CASE("fb_prim_transform_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_transform_if is unimplemented");
    }
    TEST_CASE("fb_prim_unique (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_unique is unimplemented");
    }
    TEST_CASE("fb_prim_unique_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_unique_by_key is unimplemented");
    }
    TEST_CASE("fb_qgemm_bias_gelu_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_qgemm_bias_gelu_int8 is unimplemented");
    }
    TEST_CASE("fb_qgemm_bias_relu_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_qgemm_bias_relu_int8 is unimplemented");
    }
    TEST_CASE("fb_qgemm_int8_asymmetric (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_qgemm_int8_asymmetric is unimplemented");
    }
    TEST_CASE("fb_radial_basis_functions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_radial_basis_functions is unimplemented");
    }
    TEST_CASE("fb_reduce_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_unified is unimplemented");
    }
    TEST_CASE("fb_reflect_positions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reflect_positions is unimplemented");
    }
    TEST_CASE("fb_ridge_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ridge_regression_fit is unimplemented");
    }
    TEST_CASE("fb_rng_bernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_bernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_beta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_beta is unimplemented");
    }
    TEST_CASE("fb_rng_binomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_binomial is unimplemented");
    }
    TEST_CASE("fb_rng_cauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cauchy is unimplemented");
    }
    TEST_CASE("fb_rng_create_philox (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_create_philox is unimplemented");
    }
    TEST_CASE("fb_rng_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_destroy is unimplemented");
    }
    TEST_CASE("fb_rng_exponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_exponential is unimplemented");
    }
    TEST_CASE("fb_rng_gamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_gamma is unimplemented");
    }
    TEST_CASE("fb_rng_gaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_gaussian is unimplemented");
    }
    TEST_CASE("fb_rng_get_state_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_get_state_size is unimplemented");
    }
    TEST_CASE("fb_rng_lognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_lognormal is unimplemented");
    }
    TEST_CASE("fb_rng_poisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_poisson is unimplemented");
    }
    TEST_CASE("fb_rng_set_seed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_set_seed is unimplemented");
    }
    TEST_CASE("fb_rng_skip_ahead (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_skip_ahead is unimplemented");
    }
    TEST_CASE("fb_rng_uniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_uniform is unimplemented");
    }
    TEST_CASE("fb_rotate_irreps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rotate_irreps is unimplemented");
    }
    TEST_CASE("fb_rotate_spherical_harmonics (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rotate_spherical_harmonics is unimplemented");
    }
    TEST_CASE("fb_se3_convolution (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_se3_convolution is unimplemented");
    }
    TEST_CASE("fb_sparse_add (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_add is unimplemented");
    }
    TEST_CASE("fb_sparse_bicg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicg is unimplemented");
    }
    TEST_CASE("fb_sparse_bicgstab (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicgstab is unimplemented");
    }
    TEST_CASE("fb_sparse_cg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_cg is unimplemented");
    }
    TEST_CASE("fb_sparse_convert_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_convert_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_convert_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_convert_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_convert_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_convert_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_copy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_copy is unimplemented");
    }
    TEST_CASE("fb_sparse_create_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_create_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_create_csc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_csc is unimplemented");
    }
    TEST_CASE("fb_sparse_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_destroy is unimplemented");
    }
    TEST_CASE("fb_sparse_export (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_export is unimplemented");
    }
    TEST_CASE("fb_sparse_fgmres (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_fgmres is unimplemented");
    }
    TEST_CASE("fb_sparse_get_format (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_get_format is unimplemented");
    }
    TEST_CASE("fb_sparse_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_get_size is unimplemented");
    }
    TEST_CASE("fb_sparse_gmres (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_gmres is unimplemented");
    }
    TEST_CASE("fb_sparse_hermm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_hermm is unimplemented");
    }
    TEST_CASE("fb_sparse_hermv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_hermv is unimplemented");
    }
    TEST_CASE("fb_sparse_minres (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_minres is unimplemented");
    }
    TEST_CASE("fb_sparse_mm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_mm is unimplemented");
    }
    TEST_CASE("fb_sparse_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_mv is unimplemented");
    }
    TEST_CASE("fb_sparse_optimize (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_optimize is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_apply (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_apply is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_gs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_gs is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_ic0_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_ic0_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_ilu0_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_ilu0_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_ilup_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_ilup_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_jacobi_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_jacobi_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_trsv_lower (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_trsv_lower is unimplemented");
    }
    TEST_CASE("fb_sparse_prune_to_2_4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_prune_to_2_4 is unimplemented");
    }
    TEST_CASE("fb_sparse_qmr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_qmr is unimplemented");
    }
    TEST_CASE("fb_sparse_set_diag_type (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_diag_type is unimplemented");
    }
    TEST_CASE("fb_sparse_set_fill_mode (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_fill_mode is unimplemented");
    }
    TEST_CASE("fb_sparse_set_matrix_type (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_matrix_type is unimplemented");
    }
    TEST_CASE("fb_sparse_set_mm_hint (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_mm_hint is unimplemented");
    }
    TEST_CASE("fb_sparse_set_mv_hint (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_mv_hint is unimplemented");
    }
    TEST_CASE("fb_sparse_set_sv_hint (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_sv_hint is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_destroy is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_get_iters (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_get_iters is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_get_residual (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_get_residual is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_init (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_init is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_set_maxiter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_set_maxiter is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_set_precond (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_set_precond is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_set_tol (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_set_tol is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_solve (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_solve is unimplemented");
    }
    TEST_CASE("fb_sparse_spmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_spmm is unimplemented");
    }
    TEST_CASE("fb_sparse_spmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_spmv is unimplemented");
    }
    TEST_CASE("fb_sparse_structured_create_2_4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_structured_create_2_4 is unimplemented");
    }
    TEST_CASE("fb_sparse_structured_get_compression_ratio (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_structured_get_compression_ratio is unimplemented");
    }
    TEST_CASE("fb_sparse_symm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_symm is unimplemented");
    }
    TEST_CASE("fb_sparse_symv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_symv is unimplemented");
    }
    TEST_CASE("fb_sparse_syr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_syr2k is unimplemented");
    }
    TEST_CASE("fb_sparse_syrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_syrk is unimplemented");
    }
    TEST_CASE("fb_sparse_tfqmr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_tfqmr is unimplemented");
    }
    TEST_CASE("fb_sparse_trsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_trsm is unimplemented");
    }
    TEST_CASE("fb_sparse_trsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_trsv is unimplemented");
    }
    TEST_CASE("fb_spherical_harmonics (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spherical_harmonics is unimplemented");
    }
    TEST_CASE("fb_spherical_to_cartesian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spherical_to_cartesian is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_akima (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_akima is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_bessel (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_bessel is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_cubic (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_cubic is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_hermite (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_hermite is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_linear (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_linear is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_quadratic (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_quadratic is unimplemented");
    }
    TEST_CASE("fb_spline_create_2d_cubic (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_2d_cubic is unimplemented");
    }
    TEST_CASE("fb_spline_create_2d_linear (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_2d_linear is unimplemented");
    }
    TEST_CASE("fb_spline_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_destroy is unimplemented");
    }
    TEST_CASE("fb_spline_eval (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval is unimplemented");
    }
    TEST_CASE("fb_spline_eval_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_batch is unimplemented");
    }
    TEST_CASE("fb_spline_eval_derivative (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_derivative is unimplemented");
    }
    TEST_CASE("fb_spline_eval_integral (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_integral is unimplemented");
    }
    TEST_CASE("fb_spline_get_breakpoints (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_get_breakpoints is unimplemented");
    }
    TEST_CASE("fb_spline_get_coefficients (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_get_coefficients is unimplemented");
    }
    TEST_CASE("fb_spline_search_cell (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_search_cell is unimplemented");
    }
    TEST_CASE("fb_standardize (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_standardize is unimplemented");
    }
    TEST_CASE("fb_stats_central_moments (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_central_moments is unimplemented");
    }
    TEST_CASE("fb_stats_correlation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_correlation is unimplemented");
    }
    TEST_CASE("fb_stats_correlation_matrix (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_correlation_matrix is unimplemented");
    }
    TEST_CASE("fb_stats_covariance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_covariance is unimplemented");
    }
    TEST_CASE("fb_stats_covariance_matrix (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_covariance_matrix is unimplemented");
    }
    TEST_CASE("fb_stats_histogram (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_histogram is unimplemented");
    }
    TEST_CASE("fb_stats_iqr_outliers (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_iqr_outliers is unimplemented");
    }
    TEST_CASE("fb_stats_kde (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_kde is unimplemented");
    }
    TEST_CASE("fb_stats_kurtosis (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_kurtosis is unimplemented");
    }
    TEST_CASE("fb_stats_mean (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_mean is unimplemented");
    }
    TEST_CASE("fb_stats_median (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_median is unimplemented");
    }
    TEST_CASE("fb_stats_min_max (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_min_max is unimplemented");
    }
    TEST_CASE("fb_stats_modified_zscore (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_modified_zscore is unimplemented");
    }
    TEST_CASE("fb_stats_percentile (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_percentile is unimplemented");
    }
    TEST_CASE("fb_stats_quantile (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_quantile is unimplemented");
    }
    TEST_CASE("fb_stats_quartiles (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_quartiles is unimplemented");
    }
    TEST_CASE("fb_stats_raw_moments (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_raw_moments is unimplemented");
    }
    TEST_CASE("fb_stats_skewness (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_skewness is unimplemented");
    }
    TEST_CASE("fb_stats_std (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_std is unimplemented");
    }
    TEST_CASE("fb_stats_sum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_sum is unimplemented");
    }
    TEST_CASE("fb_stats_variance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_variance is unimplemented");
    }
    TEST_CASE("fb_stats_zscore (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_zscore is unimplemented");
    }
    TEST_CASE("fb_svd_truncated (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_svd_truncated is unimplemented");
    }
    TEST_CASE("fb_tensor_add (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_add is unimplemented");
    }
    TEST_CASE("fb_tensor_contract (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_contract is unimplemented");
    }
    TEST_CASE("fb_tensor_contract_batched (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_contract_batched is unimplemented");
    }
    TEST_CASE("fb_tensor_copy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_copy is unimplemented");
    }
    TEST_CASE("fb_tensor_gemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_gemm is unimplemented");
    }
    TEST_CASE("fb_tensor_hadamard (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_hadamard is unimplemented");
    }
    TEST_CASE("fb_tensor_mttkrp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_mttkrp is unimplemented");
    }
    TEST_CASE("fb_tensor_permute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_permute is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_max (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_max is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_min (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_min is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_norm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_norm is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_sum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_sum is unimplemented");
    }
    TEST_CASE("fb_tensor_reshape (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reshape is unimplemented");
    }
    TEST_CASE("fb_tensor_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_scale is unimplemented");
    }
    TEST_CASE("fb_tensor_transpose (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_transpose is unimplemented");
    }
    TEST_CASE("fb_tensor_transpose_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_transpose_scale is unimplemented");
    }
    TEST_CASE("fb_tensor_ttm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_ttm is unimplemented");
    }
    TEST_CASE("fb_tensor_ttv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_ttv is unimplemented");
    }
    TEST_CASE("fb_tensor_view (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_view is unimplemented");
    }
    TEST_CASE("fb_train_test_split (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_train_test_split is unimplemented");
    }
    TEST_CASE("fb_translate_positions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_translate_positions is unimplemented");
    }
    TEST_CASE("fb_vacos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vacos is unimplemented");
    }
    TEST_CASE("fb_vacosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vacosh is unimplemented");
    }
    TEST_CASE("fb_vasin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vasin is unimplemented");
    }
    TEST_CASE("fb_vasinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vasinh is unimplemented");
    }
    TEST_CASE("fb_vatan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vatan is unimplemented");
    }
    TEST_CASE("fb_vatanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vatanh is unimplemented");
    }
    TEST_CASE("fb_vcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcbrt is unimplemented");
    }
    TEST_CASE("fb_vcos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcos is unimplemented");
    }
    TEST_CASE("fb_vcosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcosh is unimplemented");
    }
    TEST_CASE("fb_verf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_verf is unimplemented");
    }
    TEST_CASE("fb_verfc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_verfc is unimplemented");
    }
    TEST_CASE("fb_verfinv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_verfinv is unimplemented");
    }
    TEST_CASE("fb_vexp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vexp is unimplemented");
    }
    TEST_CASE("fb_vexp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vexp2 is unimplemented");
    }
    TEST_CASE("fb_vgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vgamma is unimplemented");
    }
    TEST_CASE("fb_vinvcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vinvcbrt is unimplemented");
    }
    TEST_CASE("fb_vinvsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vinvsqrt is unimplemented");
    }
    TEST_CASE("fb_vj0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vj0 is unimplemented");
    }
    TEST_CASE("fb_vj1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vj1 is unimplemented");
    }
    TEST_CASE("fb_vlgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlgamma is unimplemented");
    }
    TEST_CASE("fb_vlog (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlog is unimplemented");
    }
    TEST_CASE("fb_vlog10 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlog10 is unimplemented");
    }
    TEST_CASE("fb_vlog2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlog2 is unimplemented");
    }
    TEST_CASE("fb_vpow (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vpow is unimplemented");
    }
    TEST_CASE("fb_vpow2o3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vpow2o3 is unimplemented");
    }
    TEST_CASE("fb_vpow3o2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vpow3o2 is unimplemented");
    }
    TEST_CASE("fb_vsin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsin is unimplemented");
    }
    TEST_CASE("fb_vsinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsinh is unimplemented");
    }
    TEST_CASE("fb_vsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsqrt is unimplemented");
    }
    TEST_CASE("fb_vtan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vtan is unimplemented");
    }
    TEST_CASE("fb_vtanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vtanh is unimplemented");
    }
    TEST_CASE("fb_vy0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vy0 is unimplemented");
    }
    TEST_CASE("fb_vy1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vy1 is unimplemented");
    }
    TEST_CASE("fb_wigner_d_matrix (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wigner_d_matrix is unimplemented");
    }
    TEST_CASE("mkl_cimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_cimatcopy is unimplemented");
    }
    TEST_CASE("mkl_cimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_cimatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_cimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_cimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_comatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatadd is unimplemented");
    }
    TEST_CASE("mkl_comatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy is unimplemented");
    }
    TEST_CASE("mkl_comatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_comatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_comatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_dimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_dimatcopy is unimplemented");
    }
    TEST_CASE("mkl_dimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_dimatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_dimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_dimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_domatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatadd is unimplemented");
    }
    TEST_CASE("mkl_domatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy is unimplemented");
    }
    TEST_CASE("mkl_domatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_domatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_domatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_jit_create_cgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_cgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_create_dgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_dgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_create_sgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_sgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_create_zgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_zgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_destroy is unimplemented");
    }
    TEST_CASE("mkl_jit_get_cgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_cgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_jit_get_dgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_dgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_jit_get_sgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_sgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_jit_get_zgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_zgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_simatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_simatcopy is unimplemented");
    }
    TEST_CASE("mkl_simatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_simatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_simatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_simatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_somatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatadd is unimplemented");
    }
    TEST_CASE("mkl_somatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy is unimplemented");
    }
    TEST_CASE("mkl_somatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_somatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_somatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_sparse_s_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_sparse_s_create_csr is unimplemented");
    }
    TEST_CASE("mkl_sparse_s_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_sparse_s_mv is unimplemented");
    }
    TEST_CASE("mkl_zimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zimatcopy is unimplemented");
    }
    TEST_CASE("mkl_zimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zimatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_zimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_zomatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatadd is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("pcamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcamax is unimplemented");
    }
    TEST_CASE("pcasum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcasum is unimplemented");
    }
    TEST_CASE("pcaxpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcaxpy is unimplemented");
    }
    TEST_CASE("pccopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pccopy is unimplemented");
    }
    TEST_CASE("pcdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcdot is unimplemented");
    }
    TEST_CASE("pcgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgbsv is unimplemented");
    }
    TEST_CASE("pcgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgbtrf is unimplemented");
    }
    TEST_CASE("pcgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgbtrs is unimplemented");
    }
    TEST_CASE("pcgebrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgebrd is unimplemented");
    }
    TEST_CASE("pcgecon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgecon is unimplemented");
    }
    TEST_CASE("pcgeequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeequ is unimplemented");
    }
    TEST_CASE("pcgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeevx is unimplemented");
    }
    TEST_CASE("pcgehrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgehrd is unimplemented");
    }
    TEST_CASE("pcgelqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgelqf is unimplemented");
    }
    TEST_CASE("pcgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgels is unimplemented");
    }
    TEST_CASE("pcgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgelss is unimplemented");
    }
    TEST_CASE("pcgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgelsy is unimplemented");
    }
    TEST_CASE("pcgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgemm is unimplemented");
    }
    TEST_CASE("pcgemv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgemv is unimplemented");
    }
    TEST_CASE("pcgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeqlf is unimplemented");
    }
    TEST_CASE("pcger (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcger is unimplemented");
    }
    TEST_CASE("pcgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgerfs is unimplemented");
    }
    TEST_CASE("pcgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgerqf is unimplemented");
    }
    TEST_CASE("pcgesdd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgesdd is unimplemented");
    }
    TEST_CASE("pcgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgesv is unimplemented");
    }
    TEST_CASE("pcgesvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgesvd is unimplemented");
    }
    TEST_CASE("pcgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgesvx is unimplemented");
    }
    TEST_CASE("pcgetrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgetrf is unimplemented");
    }
    TEST_CASE("pcgetri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgetri is unimplemented");
    }
    TEST_CASE("pcgetrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgetrs is unimplemented");
    }
    TEST_CASE("pcgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgghrd is unimplemented");
    }
    TEST_CASE("pcheequb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcheequb is unimplemented");
    }
    TEST_CASE("pcheev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcheev is unimplemented");
    }
    TEST_CASE("pcheevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcheevd is unimplemented");
    }
    TEST_CASE("pcheevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcheevx is unimplemented");
    }
    TEST_CASE("pchegst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchegst is unimplemented");
    }
    TEST_CASE("pchegv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchegv is unimplemented");
    }
    TEST_CASE("pchesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchesv is unimplemented");
    }
    TEST_CASE("pchetrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchetrd is unimplemented");
    }
    TEST_CASE("pchetrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchetrf is unimplemented");
    }
    TEST_CASE("pchetrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchetrs is unimplemented");
    }
    TEST_CASE("pcnrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcnrm2 is unimplemented");
    }
    TEST_CASE("pcpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpbsv is unimplemented");
    }
    TEST_CASE("pcpbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpbtrf is unimplemented");
    }
    TEST_CASE("pcpbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpbtrs is unimplemented");
    }
    TEST_CASE("pcpocon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpocon is unimplemented");
    }
    TEST_CASE("pcpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpoequ is unimplemented");
    }
    TEST_CASE("pcporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcporfs is unimplemented");
    }
    TEST_CASE("pcposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcposv is unimplemented");
    }
    TEST_CASE("pcposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcposvx is unimplemented");
    }
    TEST_CASE("pcpotrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpotrf is unimplemented");
    }
    TEST_CASE("pcpotri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpotri is unimplemented");
    }
    TEST_CASE("pcpotrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpotrs is unimplemented");
    }
    TEST_CASE("pcppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcppsv is unimplemented");
    }
    TEST_CASE("pcptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcptsv is unimplemented");
    }
    TEST_CASE("pcpttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpttrf is unimplemented");
    }
    TEST_CASE("pcpttrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpttrs is unimplemented");
    }
    TEST_CASE("pcscal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcscal is unimplemented");
    }
    TEST_CASE("pcswap (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcswap is unimplemented");
    }
    TEST_CASE("pcsygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsygst is unimplemented");
    }
    TEST_CASE("pcsygv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsygv is unimplemented");
    }
    TEST_CASE("pcsymm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsymm is unimplemented");
    }
    TEST_CASE("pcsymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsymv is unimplemented");
    }
    TEST_CASE("pcsyr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsyr is unimplemented");
    }
    TEST_CASE("pcsyr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsyr2 is unimplemented");
    }
    TEST_CASE("pcsyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsyr2k is unimplemented");
    }
    TEST_CASE("pcsyrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsyrk is unimplemented");
    }
    TEST_CASE("pcsysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsysv is unimplemented");
    }
    TEST_CASE("pcsytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsytrd is unimplemented");
    }
    TEST_CASE("pcsytrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsytrf is unimplemented");
    }
    TEST_CASE("pcsytrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcsytrs is unimplemented");
    }
    TEST_CASE("pctrcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrcon is unimplemented");
    }
    TEST_CASE("pctrmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrmm is unimplemented");
    }
    TEST_CASE("pctrmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrmv is unimplemented");
    }
    TEST_CASE("pctrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrrfs is unimplemented");
    }
    TEST_CASE("pctrsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrsm is unimplemented");
    }
    TEST_CASE("pctrsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrsv is unimplemented");
    }
    TEST_CASE("pctrtri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrtri is unimplemented");
    }
    TEST_CASE("pctzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctzrzf is unimplemented");
    }
    TEST_CASE("pcungqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcungqr is unimplemented");
    }
    TEST_CASE("pcunmqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcunmqr is unimplemented");
    }
    TEST_CASE("pdamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdamax is unimplemented");
    }
    TEST_CASE("pdasum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdasum is unimplemented");
    }
    TEST_CASE("pdaxpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdaxpy is unimplemented");
    }
    TEST_CASE("pdcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdcopy is unimplemented");
    }
    TEST_CASE("pddot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pddot is unimplemented");
    }
    TEST_CASE("pdgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgbsv is unimplemented");
    }
    TEST_CASE("pdgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgbtrf is unimplemented");
    }
    TEST_CASE("pdgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgbtrs is unimplemented");
    }
    TEST_CASE("pdgebrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgebrd is unimplemented");
    }
    TEST_CASE("pdgecon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgecon is unimplemented");
    }
    TEST_CASE("pdgeequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgeequ is unimplemented");
    }
    TEST_CASE("pdgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgeevx is unimplemented");
    }
    TEST_CASE("pdgehrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgehrd is unimplemented");
    }
    TEST_CASE("pdgelqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgelqf is unimplemented");
    }
    TEST_CASE("pdgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgels is unimplemented");
    }
    TEST_CASE("pdgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgelss is unimplemented");
    }
    TEST_CASE("pdgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgelsy is unimplemented");
    }
    TEST_CASE("pdgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgemm is unimplemented");
    }
    TEST_CASE("pdgemv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgemv is unimplemented");
    }
    TEST_CASE("pdgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgeqlf is unimplemented");
    }
    TEST_CASE("pdger (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdger is unimplemented");
    }
    TEST_CASE("pdgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgerfs is unimplemented");
    }
    TEST_CASE("pdgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgerqf is unimplemented");
    }
    TEST_CASE("pdgesdd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgesdd is unimplemented");
    }
    TEST_CASE("pdgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgesv is unimplemented");
    }
    TEST_CASE("pdgesvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgesvd is unimplemented");
    }
    TEST_CASE("pdgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgesvx is unimplemented");
    }
    TEST_CASE("pdgetrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgetrf is unimplemented");
    }
    TEST_CASE("pdgetri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgetri is unimplemented");
    }
    TEST_CASE("pdgetrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgetrs is unimplemented");
    }
    TEST_CASE("pdgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgghrd is unimplemented");
    }
    TEST_CASE("pdnrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdnrm2 is unimplemented");
    }
    TEST_CASE("pdorgqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdorgqr is unimplemented");
    }
    TEST_CASE("pdormqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdormqr is unimplemented");
    }
    TEST_CASE("pdpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpbsv is unimplemented");
    }
    TEST_CASE("pdpbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpbtrf is unimplemented");
    }
    TEST_CASE("pdpbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpbtrs is unimplemented");
    }
    TEST_CASE("pdpocon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpocon is unimplemented");
    }
    TEST_CASE("pdpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpoequ is unimplemented");
    }
    TEST_CASE("pdporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdporfs is unimplemented");
    }
    TEST_CASE("pdposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdposv is unimplemented");
    }
    TEST_CASE("pdposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdposvx is unimplemented");
    }
    TEST_CASE("pdpotrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpotrf is unimplemented");
    }
    TEST_CASE("pdpotri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpotri is unimplemented");
    }
    TEST_CASE("pdpotrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpotrs is unimplemented");
    }
    TEST_CASE("pdppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdppsv is unimplemented");
    }
    TEST_CASE("pdptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdptsv is unimplemented");
    }
    TEST_CASE("pdpttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpttrf is unimplemented");
    }
    TEST_CASE("pdpttrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpttrs is unimplemented");
    }
    TEST_CASE("pdscal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdscal is unimplemented");
    }
    TEST_CASE("pdswap (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdswap is unimplemented");
    }
    TEST_CASE("pdsyequb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyequb is unimplemented");
    }
    TEST_CASE("pdsyev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyev is unimplemented");
    }
    TEST_CASE("pdsyevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyevd is unimplemented");
    }
    TEST_CASE("pdsyevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyevx is unimplemented");
    }
    TEST_CASE("pdsygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsygst is unimplemented");
    }
    TEST_CASE("pdsygv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsygv is unimplemented");
    }
    TEST_CASE("pdsymm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsymm is unimplemented");
    }
    TEST_CASE("pdsymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsymv is unimplemented");
    }
    TEST_CASE("pdsyr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyr is unimplemented");
    }
    TEST_CASE("pdsyr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyr2 is unimplemented");
    }
    TEST_CASE("pdsyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyr2k is unimplemented");
    }
    TEST_CASE("pdsyrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsyrk is unimplemented");
    }
    TEST_CASE("pdsysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsysv is unimplemented");
    }
    TEST_CASE("pdsytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsytrd is unimplemented");
    }
    TEST_CASE("pdsytrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsytrf is unimplemented");
    }
    TEST_CASE("pdsytrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsytrs is unimplemented");
    }
    TEST_CASE("pdtrcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrcon is unimplemented");
    }
    TEST_CASE("pdtrmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrmm is unimplemented");
    }
    TEST_CASE("pdtrmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrmv is unimplemented");
    }
    TEST_CASE("pdtrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrrfs is unimplemented");
    }
    TEST_CASE("pdtrsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrsm is unimplemented");
    }
    TEST_CASE("pdtrsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrsv is unimplemented");
    }
    TEST_CASE("pdtrtri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtrtri is unimplemented");
    }
    TEST_CASE("pdtzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdtzrzf is unimplemented");
    }
    TEST_CASE("psamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psamax is unimplemented");
    }
    TEST_CASE("psasum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psasum is unimplemented");
    }
    TEST_CASE("psaxpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psaxpy is unimplemented");
    }
    TEST_CASE("pscopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pscopy is unimplemented");
    }
    TEST_CASE("psdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psdot is unimplemented");
    }
    TEST_CASE("psgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgbsv is unimplemented");
    }
    TEST_CASE("psgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgbtrf is unimplemented");
    }
    TEST_CASE("psgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgbtrs is unimplemented");
    }
    TEST_CASE("psgebrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgebrd is unimplemented");
    }
    TEST_CASE("psgecon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgecon is unimplemented");
    }
    TEST_CASE("psgeequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgeequ is unimplemented");
    }
    TEST_CASE("psgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgeevx is unimplemented");
    }
    TEST_CASE("psgehrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgehrd is unimplemented");
    }
    TEST_CASE("psgelqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgelqf is unimplemented");
    }
    TEST_CASE("psgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgels is unimplemented");
    }
    TEST_CASE("psgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgelss is unimplemented");
    }
    TEST_CASE("psgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgelsy is unimplemented");
    }
    TEST_CASE("psgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgemm is unimplemented");
    }
    TEST_CASE("psgemv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgemv is unimplemented");
    }
    TEST_CASE("psgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgeqlf is unimplemented");
    }
    TEST_CASE("psger (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psger is unimplemented");
    }
    TEST_CASE("psgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgerfs is unimplemented");
    }
    TEST_CASE("psgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgerqf is unimplemented");
    }
    TEST_CASE("psgesdd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgesdd is unimplemented");
    }
    TEST_CASE("psgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgesv is unimplemented");
    }
    TEST_CASE("psgesvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgesvd is unimplemented");
    }
    TEST_CASE("psgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgesvx is unimplemented");
    }
    TEST_CASE("psgetrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgetrf is unimplemented");
    }
    TEST_CASE("psgetri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgetri is unimplemented");
    }
    TEST_CASE("psgetrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgetrs is unimplemented");
    }
    TEST_CASE("psgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgghrd is unimplemented");
    }
    TEST_CASE("psnrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psnrm2 is unimplemented");
    }
    TEST_CASE("psorgqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psorgqr is unimplemented");
    }
    TEST_CASE("psormqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psormqr is unimplemented");
    }
    TEST_CASE("pspbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspbsv is unimplemented");
    }
    TEST_CASE("pspbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspbtrf is unimplemented");
    }
    TEST_CASE("pspbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspbtrs is unimplemented");
    }
    TEST_CASE("pspocon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspocon is unimplemented");
    }
    TEST_CASE("pspoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspoequ is unimplemented");
    }
    TEST_CASE("psporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psporfs is unimplemented");
    }
    TEST_CASE("psposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psposv is unimplemented");
    }
    TEST_CASE("psposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psposvx is unimplemented");
    }
    TEST_CASE("pspotrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspotrf is unimplemented");
    }
    TEST_CASE("pspotri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspotri is unimplemented");
    }
    TEST_CASE("pspotrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspotrs is unimplemented");
    }
    TEST_CASE("psppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psppsv is unimplemented");
    }
    TEST_CASE("psptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psptsv is unimplemented");
    }
    TEST_CASE("pspttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspttrf is unimplemented");
    }
    TEST_CASE("pspttrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspttrs is unimplemented");
    }
    TEST_CASE("psscal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psscal is unimplemented");
    }
    TEST_CASE("psswap (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psswap is unimplemented");
    }
    TEST_CASE("pssyequb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyequb is unimplemented");
    }
    TEST_CASE("pssyev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyev is unimplemented");
    }
    TEST_CASE("pssyevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyevd is unimplemented");
    }
    TEST_CASE("pssyevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyevx is unimplemented");
    }
    TEST_CASE("pssygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssygst is unimplemented");
    }
    TEST_CASE("pssygv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssygv is unimplemented");
    }
    TEST_CASE("pssymm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssymm is unimplemented");
    }
    TEST_CASE("pssymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssymv is unimplemented");
    }
    TEST_CASE("pssyr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyr is unimplemented");
    }
    TEST_CASE("pssyr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyr2 is unimplemented");
    }
    TEST_CASE("pssyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyr2k is unimplemented");
    }
    TEST_CASE("pssyrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssyrk is unimplemented");
    }
    TEST_CASE("pssysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssysv is unimplemented");
    }
    TEST_CASE("pssytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssytrd is unimplemented");
    }
    TEST_CASE("pssytrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssytrf is unimplemented");
    }
    TEST_CASE("pssytrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssytrs is unimplemented");
    }
    TEST_CASE("pstrcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrcon is unimplemented");
    }
    TEST_CASE("pstrmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrmm is unimplemented");
    }
    TEST_CASE("pstrmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrmv is unimplemented");
    }
    TEST_CASE("pstrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrrfs is unimplemented");
    }
    TEST_CASE("pstrsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrsm is unimplemented");
    }
    TEST_CASE("pstrsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrsv is unimplemented");
    }
    TEST_CASE("pstrtri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstrtri is unimplemented");
    }
    TEST_CASE("pstzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pstzrzf is unimplemented");
    }
    TEST_CASE("pzamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzamax is unimplemented");
    }
    TEST_CASE("pzasum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzasum is unimplemented");
    }
    TEST_CASE("pzaxpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzaxpy is unimplemented");
    }
    TEST_CASE("pzcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzcopy is unimplemented");
    }
    TEST_CASE("pzdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzdot is unimplemented");
    }
    TEST_CASE("pzgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgbsv is unimplemented");
    }
    TEST_CASE("pzgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgbtrf is unimplemented");
    }
    TEST_CASE("pzgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgbtrs is unimplemented");
    }
    TEST_CASE("pzgebrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgebrd is unimplemented");
    }
    TEST_CASE("pzgecon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgecon is unimplemented");
    }
    TEST_CASE("pzgeequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeequ is unimplemented");
    }
    TEST_CASE("pzgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeevx is unimplemented");
    }
    TEST_CASE("pzgehrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgehrd is unimplemented");
    }
    TEST_CASE("pzgelqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgelqf is unimplemented");
    }
    TEST_CASE("pzgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgels is unimplemented");
    }
    TEST_CASE("pzgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgelss is unimplemented");
    }
    TEST_CASE("pzgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgelsy is unimplemented");
    }
    TEST_CASE("pzgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgemm is unimplemented");
    }
    TEST_CASE("pzgemv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgemv is unimplemented");
    }
    TEST_CASE("pzgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeqlf is unimplemented");
    }
    TEST_CASE("pzger (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzger is unimplemented");
    }
    TEST_CASE("pzgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgerfs is unimplemented");
    }
    TEST_CASE("pzgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgerqf is unimplemented");
    }
    TEST_CASE("pzgesdd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgesdd is unimplemented");
    }
    TEST_CASE("pzgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgesv is unimplemented");
    }
    TEST_CASE("pzgesvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgesvd is unimplemented");
    }
    TEST_CASE("pzgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgesvx is unimplemented");
    }
    TEST_CASE("pzgetrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgetrf is unimplemented");
    }
    TEST_CASE("pzgetri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgetri is unimplemented");
    }
    TEST_CASE("pzgetrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgetrs is unimplemented");
    }
    TEST_CASE("pzgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgghrd is unimplemented");
    }
    TEST_CASE("pzheequb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzheequb is unimplemented");
    }
    TEST_CASE("pzheev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzheev is unimplemented");
    }
    TEST_CASE("pzheevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzheevd is unimplemented");
    }
    TEST_CASE("pzheevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzheevx is unimplemented");
    }
    TEST_CASE("pzhegst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhegst is unimplemented");
    }
    TEST_CASE("pzhegv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhegv is unimplemented");
    }
    TEST_CASE("pzhesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhesv is unimplemented");
    }
    TEST_CASE("pzhetrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhetrd is unimplemented");
    }
    TEST_CASE("pzhetrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhetrf is unimplemented");
    }
    TEST_CASE("pzhetrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhetrs is unimplemented");
    }
    TEST_CASE("pznrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pznrm2 is unimplemented");
    }
    TEST_CASE("pzpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpbsv is unimplemented");
    }
    TEST_CASE("pzpbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpbtrf is unimplemented");
    }
    TEST_CASE("pzpbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpbtrs is unimplemented");
    }
    TEST_CASE("pzpocon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpocon is unimplemented");
    }
    TEST_CASE("pzpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpoequ is unimplemented");
    }
    TEST_CASE("pzporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzporfs is unimplemented");
    }
    TEST_CASE("pzposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzposv is unimplemented");
    }
    TEST_CASE("pzposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzposvx is unimplemented");
    }
    TEST_CASE("pzpotrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpotrf is unimplemented");
    }
    TEST_CASE("pzpotri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpotri is unimplemented");
    }
    TEST_CASE("pzpotrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpotrs is unimplemented");
    }
    TEST_CASE("pzppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzppsv is unimplemented");
    }
    TEST_CASE("pzptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzptsv is unimplemented");
    }
    TEST_CASE("pzpttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpttrf is unimplemented");
    }
    TEST_CASE("pzpttrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpttrs is unimplemented");
    }
    TEST_CASE("pzscal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzscal is unimplemented");
    }
    TEST_CASE("pzswap (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzswap is unimplemented");
    }
    TEST_CASE("pzsygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsygst is unimplemented");
    }
    TEST_CASE("pzsygv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsygv is unimplemented");
    }
    TEST_CASE("pzsymm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsymm is unimplemented");
    }
    TEST_CASE("pzsymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsymv is unimplemented");
    }
    TEST_CASE("pzsyr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsyr is unimplemented");
    }
    TEST_CASE("pzsyr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsyr2 is unimplemented");
    }
    TEST_CASE("pzsyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsyr2k is unimplemented");
    }
    TEST_CASE("pzsyrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsyrk is unimplemented");
    }
    TEST_CASE("pzsysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsysv is unimplemented");
    }
    TEST_CASE("pzsytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsytrd is unimplemented");
    }
    TEST_CASE("pzsytrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsytrf is unimplemented");
    }
    TEST_CASE("pzsytrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzsytrs is unimplemented");
    }
    TEST_CASE("pztrcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrcon is unimplemented");
    }
    TEST_CASE("pztrmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrmm is unimplemented");
    }
    TEST_CASE("pztrmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrmv is unimplemented");
    }
    TEST_CASE("pztrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrrfs is unimplemented");
    }
    TEST_CASE("pztrsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrsm is unimplemented");
    }
    TEST_CASE("pztrsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrsv is unimplemented");
    }
    TEST_CASE("pztrtri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrtri is unimplemented");
    }
    TEST_CASE("pztzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztzrzf is unimplemented");
    }
    TEST_CASE("pzungqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzungqr is unimplemented");
    }
    TEST_CASE("pzunmqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzunmqr is unimplemented");
    }
    TEST_CASE("saxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "saxpby is unimplemented");
    }
    TEST_CASE("saxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "saxpy_batch is unimplemented");
    }
    TEST_CASE("saxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "saxpy_batch_strided is unimplemented");
    }
    TEST_CASE("sbdsdc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sbdsdc is unimplemented");
    }
    TEST_CASE("sbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sbdsqr is unimplemented");
    }
    TEST_CASE("sbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sbmv is unimplemented");
    }
    TEST_CASE("scopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "scopy_batch is unimplemented");
    }
    TEST_CASE("scopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "scopy_batch_strided is unimplemented");
    }
    TEST_CASE("scsum1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "scsum1 is unimplemented");
    }
    TEST_CASE("sdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sdgmm_batch is unimplemented");
    }
    TEST_CASE("sdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("sdsdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sdsdot is unimplemented");
    }
    TEST_CASE("sgbmvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbmvx is unimplemented");
    }
    TEST_CASE("sgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbrfs is unimplemented");
    }
    TEST_CASE("sgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbsv is unimplemented");
    }
    TEST_CASE("sgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbsvx is unimplemented");
    }
    TEST_CASE("sgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbtrf is unimplemented");
    }
    TEST_CASE("sgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbtrs is unimplemented");
    }
    TEST_CASE("sgebak (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgebak is unimplemented");
    }
    TEST_CASE("sgebal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgebal is unimplemented");
    }
    TEST_CASE("sgebd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgebd2 is unimplemented");
    }
    TEST_CASE("sgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgees is unimplemented");
    }
    TEST_CASE("sgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeesx is unimplemented");
    }
    TEST_CASE("sgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeevx is unimplemented");
    }
    TEST_CASE("sgehd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgehd2 is unimplemented");
    }
    TEST_CASE("sgelq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelq2 is unimplemented");
    }
    TEST_CASE("sgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgels is unimplemented");
    }
    TEST_CASE("sgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelsd is unimplemented");
    }
    TEST_CASE("sgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelss is unimplemented");
    }
    TEST_CASE("sgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelsy is unimplemented");
    }
    TEST_CASE("sgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm3m_batch is unimplemented");
    }
    TEST_CASE("sgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("sgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_compute is unimplemented");
    }
    TEST_CASE("sgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_pack is unimplemented");
    }
    TEST_CASE("sgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("sgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_ptr is unimplemented");
    }
    TEST_CASE("sgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemmt is unimplemented");
    }
    TEST_CASE("sgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemv_batch is unimplemented");
    }
    TEST_CASE("sgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemv_batch_strided is unimplemented");
    }
    TEST_CASE("sgeql2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeql2 is unimplemented");
    }
    TEST_CASE("sgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeqlf is unimplemented");
    }
    TEST_CASE("sgeqp3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeqp3 is unimplemented");
    }
    TEST_CASE("sgeqpf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeqpf is unimplemented");
    }
    TEST_CASE("sgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgerfs is unimplemented");
    }
    TEST_CASE("sgerq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgerq2 is unimplemented");
    }
    TEST_CASE("sgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgerqf is unimplemented");
    }
    TEST_CASE("sgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgesv is unimplemented");
    }
    TEST_CASE("sgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgesvx is unimplemented");
    }
    TEST_CASE("sgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgesvxx is unimplemented");
    }
    TEST_CASE("sgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgges is unimplemented");
    }
    TEST_CASE("sggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggesx is unimplemented");
    }
    TEST_CASE("sggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggev is unimplemented");
    }
    TEST_CASE("sggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggevx is unimplemented");
    }
    TEST_CASE("sggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggglm is unimplemented");
    }
    TEST_CASE("sgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgghrd is unimplemented");
    }
    TEST_CASE("sgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgglse is unimplemented");
    }
    TEST_CASE("sggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggsvd is unimplemented");
    }
    TEST_CASE("sgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgtrfs is unimplemented");
    }
    TEST_CASE("sgtsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgtsv is unimplemented");
    }
    TEST_CASE("sgtsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgtsvx is unimplemented");
    }
    TEST_CASE("shbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shbmv is unimplemented");
    }
    TEST_CASE("sher (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sher is unimplemented");
    }
    TEST_CASE("sher2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sher2 is unimplemented");
    }
    TEST_CASE("shetd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shetd2 is unimplemented");
    }
    TEST_CASE("shgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shgeqz is unimplemented");
    }
    TEST_CASE("shpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shpmv is unimplemented");
    }
    TEST_CASE("shseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shseqr is unimplemented");
    }
    TEST_CASE("simatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "simatcopy is unimplemented");
    }
    TEST_CASE("simatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "simatcopy_batch is unimplemented");
    }
    TEST_CASE("simatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "simatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("sla_gbamv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sla_gbamv is unimplemented");
    }
    TEST_CASE("slabad (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slabad is unimplemented");
    }
    TEST_CASE("slabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slabrd is unimplemented");
    }
    TEST_CASE("slacon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slacon is unimplemented");
    }
    TEST_CASE("slacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slacpy is unimplemented");
    }
    TEST_CASE("sladiv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sladiv is unimplemented");
    }
    TEST_CASE("slaebz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaebz is unimplemented");
    }
    TEST_CASE("slaed0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed0 is unimplemented");
    }
    TEST_CASE("slaed1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed1 is unimplemented");
    }
    TEST_CASE("slaed2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed2 is unimplemented");
    }
    TEST_CASE("slaed3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed3 is unimplemented");
    }
    TEST_CASE("slaed4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed4 is unimplemented");
    }
    TEST_CASE("slaed5 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed5 is unimplemented");
    }
    TEST_CASE("slaed6 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed6 is unimplemented");
    }
    TEST_CASE("slaed7 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed7 is unimplemented");
    }
    TEST_CASE("slaed8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed8 is unimplemented");
    }
    TEST_CASE("slaed9 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaed9 is unimplemented");
    }
    TEST_CASE("slaeda (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaeda is unimplemented");
    }
    TEST_CASE("slaein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaein is unimplemented");
    }
    TEST_CASE("slaev2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaev2 is unimplemented");
    }
    TEST_CASE("slaexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaexc is unimplemented");
    }
    TEST_CASE("slags2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slags2 is unimplemented");
    }
    TEST_CASE("slagtf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slagtf is unimplemented");
    }
    TEST_CASE("slagtm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slagtm is unimplemented");
    }
    TEST_CASE("slagts (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slagts is unimplemented");
    }
    TEST_CASE("slagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slagv2 is unimplemented");
    }
    TEST_CASE("slahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slahqr is unimplemented");
    }
    TEST_CASE("slahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slahrd is unimplemented");
    }
    TEST_CASE("slaic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaic1 is unimplemented");
    }
    TEST_CASE("slaln2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaln2 is unimplemented");
    }
    TEST_CASE("slamch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slamch is unimplemented");
    }
    TEST_CASE("slangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slangb is unimplemented");
    }
    TEST_CASE("slange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slange is unimplemented");
    }
    TEST_CASE("slangt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slangt is unimplemented");
    }
    TEST_CASE("slanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slanhs is unimplemented");
    }
    TEST_CASE("slansb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slansb is unimplemented");
    }
    TEST_CASE("slansp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slansp is unimplemented");
    }
    TEST_CASE("slanst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slanst is unimplemented");
    }
    TEST_CASE("slansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slansy is unimplemented");
    }
    TEST_CASE("slantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slantb is unimplemented");
    }
    TEST_CASE("slantp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slantp is unimplemented");
    }
    TEST_CASE("slantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slantr is unimplemented");
    }
    TEST_CASE("slapmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slapmt is unimplemented");
    }
    TEST_CASE("slapy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slapy2 is unimplemented");
    }
    TEST_CASE("slapy3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slapy3 is unimplemented");
    }
    TEST_CASE("slaqgb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqgb is unimplemented");
    }
    TEST_CASE("slaqge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqge is unimplemented");
    }
    TEST_CASE("slaqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqp2 is unimplemented");
    }
    TEST_CASE("slaqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqps is unimplemented");
    }
    TEST_CASE("slaqr0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqr0 is unimplemented");
    }
    TEST_CASE("slaqr1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqr1 is unimplemented");
    }
    TEST_CASE("slaqr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqr2 is unimplemented");
    }
    TEST_CASE("slaqsb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqsb is unimplemented");
    }
    TEST_CASE("slaqsp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqsp is unimplemented");
    }
    TEST_CASE("slaqsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqsy is unimplemented");
    }
    TEST_CASE("slar1v (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slar1v is unimplemented");
    }
    TEST_CASE("slar2v (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slar2v is unimplemented");
    }
    TEST_CASE("slarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarf is unimplemented");
    }
    TEST_CASE("slarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarfb is unimplemented");
    }
    TEST_CASE("slarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarfg is unimplemented");
    }
    TEST_CASE("slarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarft is unimplemented");
    }
    TEST_CASE("slarfx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarfx is unimplemented");
    }
    TEST_CASE("slarge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarge is unimplemented");
    }
    TEST_CASE("slarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarnv is unimplemented");
    }
    TEST_CASE("slarra (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarra is unimplemented");
    }
    TEST_CASE("slarrb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrb is unimplemented");
    }
    TEST_CASE("slarrc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrc is unimplemented");
    }
    TEST_CASE("slarrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrd is unimplemented");
    }
    TEST_CASE("slarre (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarre is unimplemented");
    }
    TEST_CASE("slarrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrf is unimplemented");
    }
    TEST_CASE("slarrj (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrj is unimplemented");
    }
    TEST_CASE("slarrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrk is unimplemented");
    }
    TEST_CASE("slarrr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrr is unimplemented");
    }
    TEST_CASE("slarrv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarrv is unimplemented");
    }
    TEST_CASE("slartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slartg is unimplemented");
    }
    TEST_CASE("slartv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slartv is unimplemented");
    }
    TEST_CASE("slarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarz is unimplemented");
    }
    TEST_CASE("slarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarzb is unimplemented");
    }
    TEST_CASE("slarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarzt is unimplemented");
    }
    TEST_CASE("slas2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slas2 is unimplemented");
    }
    TEST_CASE("slascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slascl is unimplemented");
    }
    TEST_CASE("slasd0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd0 is unimplemented");
    }
    TEST_CASE("slasd1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd1 is unimplemented");
    }
    TEST_CASE("slasd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd2 is unimplemented");
    }
    TEST_CASE("slasd3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd3 is unimplemented");
    }
    TEST_CASE("slasd4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd4 is unimplemented");
    }
    TEST_CASE("slasd5 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd5 is unimplemented");
    }
    TEST_CASE("slasd6 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd6 is unimplemented");
    }
    TEST_CASE("slasd7 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd7 is unimplemented");
    }
    TEST_CASE("slasd8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasd8 is unimplemented");
    }
    TEST_CASE("slasda (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasda is unimplemented");
    }
    TEST_CASE("slasdq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasdq is unimplemented");
    }
    TEST_CASE("slasdt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasdt is unimplemented");
    }
    TEST_CASE("slaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaset is unimplemented");
    }
    TEST_CASE("slasq1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasq1 is unimplemented");
    }
    TEST_CASE("slasq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasq2 is unimplemented");
    }
    TEST_CASE("slasq3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasq3 is unimplemented");
    }
    TEST_CASE("slasq4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasq4 is unimplemented");
    }
    TEST_CASE("slasq5 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasq5 is unimplemented");
    }
    TEST_CASE("slasq6 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasq6 is unimplemented");
    }
    TEST_CASE("slasr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasr is unimplemented");
    }
    TEST_CASE("slasrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasrt is unimplemented");
    }
    TEST_CASE("slassq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slassq is unimplemented");
    }
    TEST_CASE("slasv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasv2 is unimplemented");
    }
    TEST_CASE("slaswp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaswp is unimplemented");
    }
    TEST_CASE("slatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatbs is unimplemented");
    }
    TEST_CASE("slatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatdf is unimplemented");
    }
    TEST_CASE("slatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatps is unimplemented");
    }
    TEST_CASE("slatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatrd is unimplemented");
    }
    TEST_CASE("slatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatrs is unimplemented");
    }
    TEST_CASE("slatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatrz is unimplemented");
    }
    TEST_CASE("slauu2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slauu2 is unimplemented");
    }
    TEST_CASE("slauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slauum is unimplemented");
    }
    TEST_CASE("somatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatadd is unimplemented");
    }
    TEST_CASE("somatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy is unimplemented");
    }
    TEST_CASE("somatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy2 is unimplemented");
    }
    TEST_CASE("somatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy_batch is unimplemented");
    }
    TEST_CASE("somatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("sorg2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorg2l is unimplemented");
    }
    TEST_CASE("sorgbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgbr is unimplemented");
    }
    TEST_CASE("sorghr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorghr is unimplemented");
    }
    TEST_CASE("sorgl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgl2 is unimplemented");
    }
    TEST_CASE("sorglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorglq is unimplemented");
    }
    TEST_CASE("sorgql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgql is unimplemented");
    }
    TEST_CASE("sorgr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgr2 is unimplemented");
    }
    TEST_CASE("sorgrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgrq is unimplemented");
    }
    TEST_CASE("sorgtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgtr is unimplemented");
    }
    TEST_CASE("sormbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormbr is unimplemented");
    }
    TEST_CASE("sormhr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormhr is unimplemented");
    }
    TEST_CASE("sormql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormql is unimplemented");
    }
    TEST_CASE("sormr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormr3 is unimplemented");
    }
    TEST_CASE("sormrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormrq is unimplemented");
    }
    TEST_CASE("sormrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormrz is unimplemented");
    }
    TEST_CASE("sparse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sparse is unimplemented");
    }
    TEST_CASE("spbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbrfs is unimplemented");
    }
    TEST_CASE("spbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbsv is unimplemented");
    }
    TEST_CASE("spbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbsvx is unimplemented");
    }
    TEST_CASE("spbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbtrs is unimplemented");
    }
    TEST_CASE("sporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sporfs is unimplemented");
    }
    TEST_CASE("sposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sposv is unimplemented");
    }
    TEST_CASE("sposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sposvx is unimplemented");
    }
    TEST_CASE("sposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sposvxx is unimplemented");
    }
    TEST_CASE("sppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sppcon is unimplemented");
    }
    TEST_CASE("spprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spprfs is unimplemented");
    }
    TEST_CASE("sppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sppsv is unimplemented");
    }
    TEST_CASE("sppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sppsvx is unimplemented");
    }
    TEST_CASE("spptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spptri is unimplemented");
    }
    TEST_CASE("spptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spptrs is unimplemented");
    }
    TEST_CASE("spteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spteqr is unimplemented");
    }
    TEST_CASE("sptrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sptrfs is unimplemented");
    }
    TEST_CASE("sptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sptsv is unimplemented");
    }
    TEST_CASE("sptsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sptsvx is unimplemented");
    }
    TEST_CASE("srotm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "srotm is unimplemented");
    }
    TEST_CASE("srotmg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "srotmg is unimplemented");
    }
    TEST_CASE("srscl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "srscl is unimplemented");
    }
    TEST_CASE("ssbev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbev is unimplemented");
    }
    TEST_CASE("ssbevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbevd is unimplemented");
    }
    TEST_CASE("ssbevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbevx is unimplemented");
    }
    TEST_CASE("ssbgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbgv is unimplemented");
    }
    TEST_CASE("ssbgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbgvd is unimplemented");
    }
    TEST_CASE("ssbgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbgvx is unimplemented");
    }
    TEST_CASE("ssbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbtrf is unimplemented");
    }
    TEST_CASE("sspcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspcon is unimplemented");
    }
    TEST_CASE("sspev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspev is unimplemented");
    }
    TEST_CASE("sspevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspevd is unimplemented");
    }
    TEST_CASE("sspevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspevx is unimplemented");
    }
    TEST_CASE("sspgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspgv is unimplemented");
    }
    TEST_CASE("sspgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspgvd is unimplemented");
    }
    TEST_CASE("sspgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspgvx is unimplemented");
    }
    TEST_CASE("ssprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssprfs is unimplemented");
    }
    TEST_CASE("sspsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspsv is unimplemented");
    }
    TEST_CASE("sspsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspsvx is unimplemented");
    }
    TEST_CASE("ssptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssptrf is unimplemented");
    }
    TEST_CASE("ssptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssptri is unimplemented");
    }
    TEST_CASE("ssptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssptrs is unimplemented");
    }
    TEST_CASE("sstebz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstebz is unimplemented");
    }
    TEST_CASE("sstedc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstedc is unimplemented");
    }
    TEST_CASE("sstegr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstegr is unimplemented");
    }
    TEST_CASE("sstein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstein is unimplemented");
    }
    TEST_CASE("ssteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssteqr is unimplemented");
    }
    TEST_CASE("ssterf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssterf is unimplemented");
    }
    TEST_CASE("sstev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstev is unimplemented");
    }
    TEST_CASE("sstevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstevd is unimplemented");
    }
    TEST_CASE("sstevr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstevr is unimplemented");
    }
    TEST_CASE("sstevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstevx is unimplemented");
    }
    TEST_CASE("ssyevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyevd is unimplemented");
    }
    TEST_CASE("ssyevr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyevr is unimplemented");
    }
    TEST_CASE("ssyevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyevx is unimplemented");
    }
    TEST_CASE("ssygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssygst is unimplemented");
    }
    TEST_CASE("ssygvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssygvd is unimplemented");
    }
    TEST_CASE("ssygvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssygvx is unimplemented");
    }
    TEST_CASE("ssymm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssymm is unimplemented");
    }
    TEST_CASE("ssymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssymm_batch is unimplemented");
    }
    TEST_CASE("ssyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyr2k is unimplemented");
    }
    TEST_CASE("ssyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyr2k_batch is unimplemented");
    }
    TEST_CASE("ssyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyrfs is unimplemented");
    }
    TEST_CASE("ssyrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyrk is unimplemented");
    }
    TEST_CASE("ssyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyrk_batch is unimplemented");
    }
    TEST_CASE("ssysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssysv is unimplemented");
    }
    TEST_CASE("ssysvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssysvx is unimplemented");
    }
    TEST_CASE("ssysvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssysvxx is unimplemented");
    }
    TEST_CASE("ssytrf_aa (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytrf_aa is unimplemented");
    }
    TEST_CASE("ssytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytrf_rook is unimplemented");
    }
    TEST_CASE("ssytri2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytri2 is unimplemented");
    }
    TEST_CASE("stbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stbrfs is unimplemented");
    }
    TEST_CASE("stbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stbtrs is unimplemented");
    }
    TEST_CASE("stgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgevc is unimplemented");
    }
    TEST_CASE("stgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgex2 is unimplemented");
    }
    TEST_CASE("stgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgexc is unimplemented");
    }
    TEST_CASE("stgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsen is unimplemented");
    }
    TEST_CASE("stgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsja is unimplemented");
    }
    TEST_CASE("stgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsna is unimplemented");
    }
    TEST_CASE("stgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsy2 is unimplemented");
    }
    TEST_CASE("stgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsyl is unimplemented");
    }
    TEST_CASE("stprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stprfs is unimplemented");
    }
    TEST_CASE("stptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stptri is unimplemented");
    }
    TEST_CASE("stptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stptrs is unimplemented");
    }
    TEST_CASE("strevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strevc is unimplemented");
    }
    TEST_CASE("strmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strmm is unimplemented");
    }
    TEST_CASE("strrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strrfs is unimplemented");
    }
    TEST_CASE("strsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strsm is unimplemented");
    }
    TEST_CASE("strsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strsm_batch is unimplemented");
    }
    TEST_CASE("strsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strsm_batch_strided is unimplemented");
    }
    TEST_CASE("stzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stzrzf is unimplemented");
    }
    TEST_CASE("zaxpby (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zaxpby is unimplemented");
    }
    TEST_CASE("zaxpy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zaxpy_batch is unimplemented");
    }
    TEST_CASE("zaxpy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zaxpy_batch_strided is unimplemented");
    }
    TEST_CASE("zbdsdc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zbdsdc is unimplemented");
    }
    TEST_CASE("zbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zbdsqr is unimplemented");
    }
    TEST_CASE("zcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zcopy_batch is unimplemented");
    }
    TEST_CASE("zcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zcopy_batch_strided is unimplemented");
    }
    TEST_CASE("zdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zdgmm_batch is unimplemented");
    }
    TEST_CASE("zdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("zdrscl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zdrscl is unimplemented");
    }
    TEST_CASE("zdscal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zdscal is unimplemented");
    }
    TEST_CASE("zgbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbcon is unimplemented");
    }
    TEST_CASE("zgbequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbequ is unimplemented");
    }
    TEST_CASE("zgbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbmv is unimplemented");
    }
    TEST_CASE("zgbmvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbmvx is unimplemented");
    }
    TEST_CASE("zgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbrfs is unimplemented");
    }
    TEST_CASE("zgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbsv is unimplemented");
    }
    TEST_CASE("zgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbsvx is unimplemented");
    }
    TEST_CASE("zgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbtrf is unimplemented");
    }
    TEST_CASE("zgebak (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgebak is unimplemented");
    }
    TEST_CASE("zgebal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgebal is unimplemented");
    }
    TEST_CASE("zgebd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgebd2 is unimplemented");
    }
    TEST_CASE("zgeequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeequ is unimplemented");
    }
    TEST_CASE("zgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgees is unimplemented");
    }
    TEST_CASE("zgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeesx is unimplemented");
    }
    TEST_CASE("zgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeevx is unimplemented");
    }
    TEST_CASE("zgehd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgehd2 is unimplemented");
    }
    TEST_CASE("zgelq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelq2 is unimplemented");
    }
    TEST_CASE("zgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgels is unimplemented");
    }
    TEST_CASE("zgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelsd is unimplemented");
    }
    TEST_CASE("zgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelss is unimplemented");
    }
    TEST_CASE("zgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelsy is unimplemented");
    }
    TEST_CASE("zgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm3m_batch is unimplemented");
    }
    TEST_CASE("zgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("zgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_compute is unimplemented");
    }
    TEST_CASE("zgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_pack is unimplemented");
    }
    TEST_CASE("zgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("zgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_ptr is unimplemented");
    }
    TEST_CASE("zgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemmt is unimplemented");
    }
    TEST_CASE("zgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemv_batch is unimplemented");
    }
    TEST_CASE("zgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemv_batch_strided is unimplemented");
    }
    TEST_CASE("zgeql2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeql2 is unimplemented");
    }
    TEST_CASE("zgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeqlf is unimplemented");
    }
    TEST_CASE("zgeqp3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeqp3 is unimplemented");
    }
    TEST_CASE("zgeqpf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeqpf is unimplemented");
    }
    TEST_CASE("zgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgerfs is unimplemented");
    }
    TEST_CASE("zgerq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgerq2 is unimplemented");
    }
    TEST_CASE("zgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgerqf is unimplemented");
    }
    TEST_CASE("zgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgesv is unimplemented");
    }
    TEST_CASE("zgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgesvx is unimplemented");
    }
    TEST_CASE("zgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgesvxx is unimplemented");
    }
    TEST_CASE("zgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgges is unimplemented");
    }
    TEST_CASE("zggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggesx is unimplemented");
    }
    TEST_CASE("zggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggev is unimplemented");
    }
    TEST_CASE("zggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggevx is unimplemented");
    }
    TEST_CASE("zggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggglm is unimplemented");
    }
    TEST_CASE("zgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgghrd is unimplemented");
    }
    TEST_CASE("zgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgglse is unimplemented");
    }
    TEST_CASE("zggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggsvd is unimplemented");
    }
    TEST_CASE("zgtcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgtcon is unimplemented");
    }
    TEST_CASE("zgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgtrfs is unimplemented");
    }
    TEST_CASE("zgtsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgtsv is unimplemented");
    }
    TEST_CASE("zgtsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgtsvx is unimplemented");
    }
    TEST_CASE("zhbev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbev is unimplemented");
    }
    TEST_CASE("zhbevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbevd is unimplemented");
    }
    TEST_CASE("zhbevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbevx is unimplemented");
    }
    TEST_CASE("zhbgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbgv is unimplemented");
    }
    TEST_CASE("zhbgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbgvd is unimplemented");
    }
    TEST_CASE("zhbgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbgvx is unimplemented");
    }
    TEST_CASE("zhbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbmv is unimplemented");
    }
    TEST_CASE("zhbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbtrf is unimplemented");
    }
    TEST_CASE("zheevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zheevd is unimplemented");
    }
    TEST_CASE("zheevr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zheevr is unimplemented");
    }
    TEST_CASE("zheevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zheevx is unimplemented");
    }
    TEST_CASE("zhegst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhegst is unimplemented");
    }
    TEST_CASE("zhegvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhegvd is unimplemented");
    }
    TEST_CASE("zhegvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhegvx is unimplemented");
    }
    TEST_CASE("zherfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zherfs is unimplemented");
    }
    TEST_CASE("zhesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhesv is unimplemented");
    }
    TEST_CASE("zhesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhesvx is unimplemented");
    }
    TEST_CASE("zhesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhesvxx is unimplemented");
    }
    TEST_CASE("zhetrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhetrf_rook is unimplemented");
    }
    TEST_CASE("zhgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhgeqz is unimplemented");
    }
    TEST_CASE("zhpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpcon is unimplemented");
    }
    TEST_CASE("zhpev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpev is unimplemented");
    }
    TEST_CASE("zhpevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpevd is unimplemented");
    }
    TEST_CASE("zhpevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpevx is unimplemented");
    }
    TEST_CASE("zhpgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpgv is unimplemented");
    }
    TEST_CASE("zhpgvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpgvd is unimplemented");
    }
    TEST_CASE("zhpgvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpgvx is unimplemented");
    }
    TEST_CASE("zhpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpmv is unimplemented");
    }
    TEST_CASE("zhpr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpr is unimplemented");
    }
    TEST_CASE("zhpr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpr2 is unimplemented");
    }
    TEST_CASE("zhprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhprfs is unimplemented");
    }
    TEST_CASE("zhpsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpsv is unimplemented");
    }
    TEST_CASE("zhptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhptrf is unimplemented");
    }
    TEST_CASE("zhptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhptri is unimplemented");
    }
    TEST_CASE("zhptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhptrs is unimplemented");
    }
    TEST_CASE("zhseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhseqr is unimplemented");
    }
    TEST_CASE("zimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zimatcopy is unimplemented");
    }
    TEST_CASE("zimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zimatcopy_batch is unimplemented");
    }
    TEST_CASE("zimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("zla_gbamv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zla_gbamv is unimplemented");
    }
    TEST_CASE("zlabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlabrd is unimplemented");
    }
    TEST_CASE("zlacgv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlacgv is unimplemented");
    }
    TEST_CASE("zlacon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlacon is unimplemented");
    }
    TEST_CASE("zlacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlacpy is unimplemented");
    }
    TEST_CASE("zlacrm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlacrm is unimplemented");
    }
    TEST_CASE("zlacrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlacrt is unimplemented");
    }
    TEST_CASE("zlaein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaein is unimplemented");
    }
    TEST_CASE("zlaesy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaesy is unimplemented");
    }
    TEST_CASE("zlaexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaexc is unimplemented");
    }
    TEST_CASE("zlags2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlags2 is unimplemented");
    }
    TEST_CASE("zlagtf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlagtf is unimplemented");
    }
    TEST_CASE("zlagtm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlagtm is unimplemented");
    }
    TEST_CASE("zlagts (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlagts is unimplemented");
    }
    TEST_CASE("zlagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlagv2 is unimplemented");
    }
    TEST_CASE("zlahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlahqr is unimplemented");
    }
    TEST_CASE("zlahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlahrd is unimplemented");
    }
    TEST_CASE("zlaic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaic1 is unimplemented");
    }
    TEST_CASE("zlangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlangb is unimplemented");
    }
    TEST_CASE("zlange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlange is unimplemented");
    }
    TEST_CASE("zlangt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlangt is unimplemented");
    }
    TEST_CASE("zlanhb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlanhb is unimplemented");
    }
    TEST_CASE("zlanhe (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlanhe is unimplemented");
    }
    TEST_CASE("zlanhp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlanhp is unimplemented");
    }
    TEST_CASE("zlanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlanhs is unimplemented");
    }
    TEST_CASE("zlansb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlansb is unimplemented");
    }
    TEST_CASE("zlansp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlansp is unimplemented");
    }
    TEST_CASE("zlansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlansy is unimplemented");
    }
    TEST_CASE("zlantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlantb is unimplemented");
    }
    TEST_CASE("zlantp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlantp is unimplemented");
    }
    TEST_CASE("zlantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlantr is unimplemented");
    }
    TEST_CASE("zlapmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlapmt is unimplemented");
    }
    TEST_CASE("zlaqgb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqgb is unimplemented");
    }
    TEST_CASE("zlaqge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqge is unimplemented");
    }
    TEST_CASE("zlaqhe (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqhe is unimplemented");
    }
    TEST_CASE("zlaqhp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqhp is unimplemented");
    }
    TEST_CASE("zlaqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqp2 is unimplemented");
    }
    TEST_CASE("zlaqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqps is unimplemented");
    }
    TEST_CASE("zlaqsb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqsb is unimplemented");
    }
    TEST_CASE("zlaqsp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqsp is unimplemented");
    }
    TEST_CASE("zlaqsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqsy is unimplemented");
    }
    TEST_CASE("zlarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarf is unimplemented");
    }
    TEST_CASE("zlarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarfb is unimplemented");
    }
    TEST_CASE("zlarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarfg is unimplemented");
    }
    TEST_CASE("zlarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarft is unimplemented");
    }
    TEST_CASE("zlarfx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarfx is unimplemented");
    }
    TEST_CASE("zlargv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlargv is unimplemented");
    }
    TEST_CASE("zlarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarnv is unimplemented");
    }
    TEST_CASE("zlartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlartg is unimplemented");
    }
    TEST_CASE("zlartv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlartv is unimplemented");
    }
    TEST_CASE("zlarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarz is unimplemented");
    }
    TEST_CASE("zlarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarzb is unimplemented");
    }
    TEST_CASE("zlarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarzt is unimplemented");
    }
    TEST_CASE("zlascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlascl is unimplemented");
    }
    TEST_CASE("zlaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaset is unimplemented");
    }
    TEST_CASE("zlassq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlassq is unimplemented");
    }
    TEST_CASE("zlaswp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaswp is unimplemented");
    }
    TEST_CASE("zlatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatbs is unimplemented");
    }
    TEST_CASE("zlatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatdf is unimplemented");
    }
    TEST_CASE("zlatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatps is unimplemented");
    }
    TEST_CASE("zlatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatrd is unimplemented");
    }
    TEST_CASE("zlatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatrs is unimplemented");
    }
    TEST_CASE("zlatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatrz is unimplemented");
    }
    TEST_CASE("zlauu2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlauu2 is unimplemented");
    }
    TEST_CASE("zlauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlauum is unimplemented");
    }
    TEST_CASE("znrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "znrm2 is unimplemented");
    }
    TEST_CASE("zomatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatadd is unimplemented");
    }
    TEST_CASE("zomatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy is unimplemented");
    }
    TEST_CASE("zomatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy2 is unimplemented");
    }
    TEST_CASE("zomatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy_batch is unimplemented");
    }
    TEST_CASE("zomatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("zpbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbcon is unimplemented");
    }
    TEST_CASE("zpbequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbequ is unimplemented");
    }
    TEST_CASE("zpbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbrfs is unimplemented");
    }
    TEST_CASE("zpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbsv is unimplemented");
    }
    TEST_CASE("zpbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbsvx is unimplemented");
    }
    TEST_CASE("zpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpoequ is unimplemented");
    }
    TEST_CASE("zporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zporfs is unimplemented");
    }
    TEST_CASE("zposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zposv is unimplemented");
    }
    TEST_CASE("zposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zposvx is unimplemented");
    }
    TEST_CASE("zposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zposvxx is unimplemented");
    }
    TEST_CASE("zppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppcon is unimplemented");
    }
    TEST_CASE("zppequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppequ is unimplemented");
    }
    TEST_CASE("zpprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpprfs is unimplemented");
    }
    TEST_CASE("zppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppsv is unimplemented");
    }
    TEST_CASE("zppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppsvx is unimplemented");
    }
    TEST_CASE("zpptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpptri is unimplemented");
    }
    TEST_CASE("zptcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zptcon is unimplemented");
    }
    TEST_CASE("zptrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zptrfs is unimplemented");
    }
    TEST_CASE("zptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zptsv is unimplemented");
    }
    TEST_CASE("zptsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zptsvx is unimplemented");
    }
    TEST_CASE("zrot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zrot is unimplemented");
    }
    TEST_CASE("zsbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsbmv is unimplemented");
    }
    TEST_CASE("zspcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspcon is unimplemented");
    }
    TEST_CASE("zspmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspmv is unimplemented");
    }
    TEST_CASE("zspr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspr is unimplemented");
    }
    TEST_CASE("zspr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspr2 is unimplemented");
    }
    TEST_CASE("zsprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsprfs is unimplemented");
    }
    TEST_CASE("zspsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspsv is unimplemented");
    }
    TEST_CASE("zsptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsptrf is unimplemented");
    }
    TEST_CASE("zsptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsptri is unimplemented");
    }
    TEST_CASE("zsptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsptrs is unimplemented");
    }
    TEST_CASE("zstedc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zstedc is unimplemented");
    }
    TEST_CASE("zstegr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zstegr is unimplemented");
    }
    TEST_CASE("zstein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zstein is unimplemented");
    }
    TEST_CASE("zsteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsteqr is unimplemented");
    }
    TEST_CASE("zsygst (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsygst is unimplemented");
    }
    TEST_CASE("zsygv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsygv is unimplemented");
    }
    TEST_CASE("zsygvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsygvd is unimplemented");
    }
    TEST_CASE("zsygvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsygvx is unimplemented");
    }
    TEST_CASE("zsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsymm_batch is unimplemented");
    }
    TEST_CASE("zsymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsymv is unimplemented");
    }
    TEST_CASE("zsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsyr2k_batch is unimplemented");
    }
    TEST_CASE("zsyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsyrfs is unimplemented");
    }
    TEST_CASE("zsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsyrk_batch is unimplemented");
    }
    TEST_CASE("zsysv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsysv is unimplemented");
    }
    TEST_CASE("zsysvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsysvx is unimplemented");
    }
    TEST_CASE("zsysvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsysvxx is unimplemented");
    }
    TEST_CASE("zsytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsytrd is unimplemented");
    }
    TEST_CASE("zsytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsytrf_rook is unimplemented");
    }
    TEST_CASE("ztbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztbcon is unimplemented");
    }
    TEST_CASE("ztbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztbrfs is unimplemented");
    }
    TEST_CASE("ztbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztbtrs is unimplemented");
    }
    TEST_CASE("ztgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgevc is unimplemented");
    }
    TEST_CASE("ztgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgex2 is unimplemented");
    }
    TEST_CASE("ztgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgexc is unimplemented");
    }
    TEST_CASE("ztgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsen is unimplemented");
    }
    TEST_CASE("ztgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsja is unimplemented");
    }
    TEST_CASE("ztgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsna is unimplemented");
    }
    TEST_CASE("ztgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsy2 is unimplemented");
    }
    TEST_CASE("ztgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsyl is unimplemented");
    }
    TEST_CASE("ztpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztpcon is unimplemented");
    }
    TEST_CASE("ztprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztprfs is unimplemented");
    }
    TEST_CASE("ztptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztptri is unimplemented");
    }
    TEST_CASE("ztptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztptrs is unimplemented");
    }
    TEST_CASE("ztrevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrevc is unimplemented");
    }
    TEST_CASE("ztrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrrfs is unimplemented");
    }
    TEST_CASE("ztrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrsm_batch is unimplemented");
    }
    TEST_CASE("ztrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrsm_batch_strided is unimplemented");
    }
    TEST_CASE("ztzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztzrzf is unimplemented");
    }
    TEST_CASE("zung2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zung2l is unimplemented");
    }
    TEST_CASE("zungbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungbr is unimplemented");
    }
    TEST_CASE("zunghr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunghr is unimplemented");
    }
    TEST_CASE("zungl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungl2 is unimplemented");
    }
    TEST_CASE("zunglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunglq is unimplemented");
    }
    TEST_CASE("zungql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungql is unimplemented");
    }
    TEST_CASE("zungr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungr2 is unimplemented");
    }
    TEST_CASE("zungrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungrq is unimplemented");
    }
    TEST_CASE("zungtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungtr is unimplemented");
    }
    TEST_CASE("zunmbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmbr is unimplemented");
    }
    TEST_CASE("zunmhr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmhr is unimplemented");
    }
    TEST_CASE("zunmlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmlq is unimplemented");
    }
    TEST_CASE("zunmql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmql is unimplemented");
    }
    TEST_CASE("zunmr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmr3 is unimplemented");
    }
    TEST_CASE("zunmrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmrq is unimplemented");
    }
    TEST_CASE("zunmrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmrz is unimplemented");
    }
}

int main(void) {
    test_missing_operations();
    print_test_summary("test_missing_extensions");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
