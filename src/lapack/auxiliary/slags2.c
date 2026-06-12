/**
 * @file slags2.c
 * @brief SLAGS2 - Compute 2-by-2 orthogonal matrices U, V, Q (single precision)
 *
 * Computes 2-by-2 orthogonal matrices U, V, Q such that the rows of
 * transformed A = U^T * A * Q and B = V^T * B * Q are parallel.
 *
 * If UPPER:
 *   A = ( A1 A2 ), B = ( B1 B2 )  (upper triangular)
 *       (  0 A3 )      (  0 B3 )
 *
 * If not UPPER:
 *   A = ( A1  0 ), B = ( B1  0 )  (lower triangular)
 *       ( A2 A3 )      ( B2 B3 )
 */
#include <blas_reference.h>
#include <math.h>

extern void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax, float *snr, float *csr, float *snl,
                    float *csl);
extern void slartg_(const float *f, const float *g, float *cs, float *sn, float *r);

LAPACK_AUX FBR_EXPORT void slags2_(int *upper, float *a1, float *a2, float *a3, float *b1, float *b2, float *b3,
                                   float *csu, float *snu, float *csv, float *snv, float *csq, float *snq) {
    float a, b, c, d;
    float s1, s2, snr, csr, snl, csl;
    float ua11r, ua12, ua21, ua22, ua22r;
    float vb11r, vb12, vb21, vb22, vb22r;
    float aua12, avb12, aua22, avb22;
    float aua21, avb21, aua11, avb11;
    float ua11, vb11;
    float r;

    if (*upper) {
        /* Upper triangular: C = A * adj(B) = ( a b ; 0 d ) */
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        b = (*a2) * (*b1) - (*a1) * (*b2);

        /* SVD of 2x2 upper triangular C */
        slasv2_(&a, &b, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabsf(csl) >= fabsf(snl) || fabsf(csr) >= fabsf(snr)) {
            ua11r = csl * (*a1);
            ua12 = csl * (*a2) + snl * (*a3);

            vb11r = csr * (*b1);
            vb12 = csr * (*b2) + snr * (*b3);

            aua12 = fabsf(csl) * fabsf(*a2) + fabsf(snl) * fabsf(*a3);
            avb12 = fabsf(csr) * fabsf(*b2) + fabsf(snr) * fabsf(*b3);

            if ((fabsf(ua11r) + fabsf(ua12)) != 0.0f) {
                if (aua12 / (fabsf(ua11r) + fabsf(ua12)) <= avb12 / (fabsf(vb11r) + fabsf(vb12))) {
                    float neg_ua11r = -ua11r;
                    slartg_(&neg_ua11r, &ua12, csq, snq, &r);
                } else {
                    float neg_vb11r = -vb11r;
                    slartg_(&neg_vb11r, &vb12, csq, snq, &r);
                }
            } else {
                float neg_vb11r = -vb11r;
                slartg_(&neg_vb11r, &vb12, csq, snq, &r);
            }

            *csu = csl;
            *snu = -snl;
            *csv = csr;
            *snv = -snr;

        } else {
            ua21 = -snl * (*a1);
            ua22 = -snl * (*a2) + csl * (*a3);

            vb21 = -snr * (*b1);
            vb22 = -snr * (*b2) + csr * (*b3);

            aua22 = fabsf(snl) * fabsf(*a2) + fabsf(csl) * fabsf(*a3);
            avb22 = fabsf(snr) * fabsf(*b2) + fabsf(csr) * fabsf(*b3);

            if ((fabsf(ua21) + fabsf(ua22)) != 0.0f) {
                if (aua22 / (fabsf(ua21) + fabsf(ua22)) <= avb22 / (fabsf(vb21) + fabsf(vb22))) {
                    float neg_ua21 = -ua21;
                    slartg_(&neg_ua21, &ua22, csq, snq, &r);
                } else {
                    float neg_vb21 = -vb21;
                    slartg_(&neg_vb21, &vb22, csq, snq, &r);
                }
            } else {
                float neg_vb21 = -vb21;
                slartg_(&neg_vb21, &vb22, csq, snq, &r);
            }

            *csu = snl;
            *snu = csl;
            *csv = snr;
            *snv = csr;
        }

    } else {
        /* Lower triangular: C = A * adj(B) = ( a 0 ; c d ) */
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        c = (*a2) * (*b3) - (*a3) * (*b2);

        /* SVD of 2x2 lower triangular C */
        slasv2_(&a, &c, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabsf(csr) >= fabsf(snr) || fabsf(csl) >= fabsf(snl)) {
            ua21 = -snr * (*a1) + csr * (*a2);
            ua22r = csr * (*a3);

            vb21 = -snl * (*b1) + csl * (*b2);
            vb22r = csl * (*b3);

            aua21 = fabsf(snr) * fabsf(*a1) + fabsf(csr) * fabsf(*a2);
            avb21 = fabsf(snl) * fabsf(*b1) + fabsf(csl) * fabsf(*b2);

            if ((fabsf(ua21) + fabsf(ua22r)) != 0.0f) {
                if (aua21 / (fabsf(ua21) + fabsf(ua22r)) <= avb21 / (fabsf(vb21) + fabsf(vb22r))) {
                    slartg_(&ua22r, &ua21, csq, snq, &r);
                } else {
                    slartg_(&vb22r, &vb21, csq, snq, &r);
                }
            } else {
                slartg_(&vb22r, &vb21, csq, snq, &r);
            }

            *csu = csr;
            *snu = -snr;
            *csv = csl;
            *snv = -snl;

        } else {
            ua11 = csr * (*a1) + snr * (*a2);
            float ua12_val = snr * (*a3);

            vb11 = csl * (*b1) + snl * (*b2);
            float vb12_val = snl * (*b3);

            aua11 = fabsf(csr) * fabsf(*a1) + fabsf(snr) * fabsf(*a2);
            avb11 = fabsf(csl) * fabsf(*b1) + fabsf(snl) * fabsf(*b2);

            if ((fabsf(ua11) + fabsf(ua12_val)) != 0.0f) {
                if (aua11 / (fabsf(ua11) + fabsf(ua12_val)) <= avb11 / (fabsf(vb11) + fabsf(vb12_val))) {
                    slartg_(&ua12_val, &ua11, csq, snq, &r);
                } else {
                    slartg_(&vb12_val, &vb11, csq, snq, &r);
                }
            } else {
                slartg_(&vb12_val, &vb11, csq, snq, &r);
            }

            *csu = snr;
            *snu = csr;
            *csv = snl;
            *snv = csl;
        }
    }
}
