/* slaneg - Count negative pivots in a twisted factorization. */
#include <blas_reference.h>

#include <math.h>

enum { FBR_SLANEG_BLKLEN = 128 };

LAPACK_AUX FBR_EXPORT int slaneg_(const int *n, const float *d, const float *lld, const float *sigma,
                                  const float *pivmin, const int *r) {
    (void)pivmin;

    if (*n <= 0) {
        return 0;
    }

    int twist = *r;
    int negcount = 0;
    float upper = -*sigma;
    float lower;

    if (twist < 1) {
        twist = 1;
    } else if (twist > *n) {
        twist = *n;
    }

    for (int block_start = 0; block_start < twist - 1; block_start += FBR_SLANEG_BLKLEN) {
        int block_end = block_start + FBR_SLANEG_BLKLEN;
        int local_negcount = 0;
        float saved_upper = upper;

        if (block_end > twist - 1) {
            block_end = twist - 1;
        }

        for (int index = block_start; index < block_end; ++index) {
            float dplus = d[index] + upper;
            float ratio;

            if (dplus < 0.0F) {
                ++local_negcount;
            }

            ratio = upper / dplus;
            upper = (ratio * lld[index]) - *sigma;
        }

        if (isnan(upper)) {
            local_negcount = 0;
            upper = saved_upper;

            for (int index = block_start; index < block_end; ++index) {
                float dplus = d[index] + upper;
                float ratio;

                if (dplus < 0.0F) {
                    ++local_negcount;
                }

                ratio = upper / dplus;
                if (isnan(ratio)) {
                    ratio = 1.0F;
                }
                upper = (ratio * lld[index]) - *sigma;
            }
        }

        negcount += local_negcount;
    }

    lower = d[*n - 1] - *sigma;
    for (int block_start = *n - 2; block_start >= twist - 1; block_start -= FBR_SLANEG_BLKLEN) {
        int block_end = block_start - FBR_SLANEG_BLKLEN + 1;
        int local_negcount = 0;
        float saved_lower = lower;

        if (block_end < twist - 1) {
            block_end = twist - 1;
        }

        for (int index = block_start; index >= block_end; --index) {
            float dminus = lld[index] + lower;
            float ratio;

            if (dminus < 0.0F) {
                ++local_negcount;
            }

            ratio = lower / dminus;
            lower = (ratio * d[index]) - *sigma;
        }

        if (isnan(lower)) {
            local_negcount = 0;
            lower = saved_lower;

            for (int index = block_start; index >= block_end; --index) {
                float dminus = lld[index] + lower;
                float ratio;

                if (dminus < 0.0F) {
                    ++local_negcount;
                }

                ratio = lower / dminus;
                if (isnan(ratio)) {
                    ratio = 1.0F;
                }
                lower = (ratio * d[index]) - *sigma;
            }
        }

        negcount += local_negcount;
    }

    if (((upper + *sigma) + lower) < 0.0F) {
        ++negcount;
    }

    return negcount;
}
