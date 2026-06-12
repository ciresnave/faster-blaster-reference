/**
 * @file dlags2.c
 * @brief DLAGS2 - Compute 2-by-2 orthogonal matrices U, V, Q (double precision)
 *
 * Computes 2-by-2 orthogonal matrices U, V, Q such that the rows of
 * transformed A = U^T * A * Q and B = V^T * B * Q are parallel.
 */
#include <blas_reference.h>
#include <math.h>

extern void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax, double *snr, double *csr,
                    double *snl, double *csl);
extern void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r);

LAPACK_AUX FBR_EXPORT void dlags2_(int *upper, double *a1, double *a2, double *a3, double *b1, double *b2, double *b3,
                                   double *csu, double *snu, double *csv, double *snv, double *csq, double *snq) {
    double a, b, c, d;
    double s1, s2, snr, csr, snl, csl;
    double ua11r, ua12, ua21, ua22, ua22r;
    double vb11r, vb12, vb21, vb22, vb22r;
    double aua12, avb12, aua22, avb22;
    double aua21, avb21, aua11, avb11;
    double ua11, vb11;
    double r;

    if (*upper) {
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        b = (*a2) * (*b1) - (*a1) * (*b2);

        dlasv2_(&a, &b, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabs(csl) >= fabs(snl) || fabs(csr) >= fabs(snr)) {
            ua11r = csl * (*a1);
            ua12 = csl * (*a2) + snl * (*a3);

            vb11r = csr * (*b1);
            vb12 = csr * (*b2) + snr * (*b3);

            aua12 = fabs(csl) * fabs(*a2) + fabs(snl) * fabs(*a3);
            avb12 = fabs(csr) * fabs(*b2) + fabs(snr) * fabs(*b3);

            if ((fabs(ua11r) + fabs(ua12)) != 0.0) {
                if (aua12 / (fabs(ua11r) + fabs(ua12)) <= avb12 / (fabs(vb11r) + fabs(vb12))) {
                    double neg_ua11r = -ua11r;
                    dlartg_(&neg_ua11r, &ua12, csq, snq, &r);
                } else {
                    double neg_vb11r = -vb11r;
                    dlartg_(&neg_vb11r, &vb12, csq, snq, &r);
                }
            } else {
                double neg_vb11r = -vb11r;
                dlartg_(&neg_vb11r, &vb12, csq, snq, &r);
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

            aua22 = fabs(snl) * fabs(*a2) + fabs(csl) * fabs(*a3);
            avb22 = fabs(snr) * fabs(*b2) + fabs(csr) * fabs(*b3);

            if ((fabs(ua21) + fabs(ua22)) != 0.0) {
                if (aua22 / (fabs(ua21) + fabs(ua22)) <= avb22 / (fabs(vb21) + fabs(vb22))) {
                    double neg_ua21 = -ua21;
                    dlartg_(&neg_ua21, &ua22, csq, snq, &r);
                } else {
                    double neg_vb21 = -vb21;
                    dlartg_(&neg_vb21, &vb22, csq, snq, &r);
                }
            } else {
                double neg_vb21 = -vb21;
                dlartg_(&neg_vb21, &vb22, csq, snq, &r);
            }

            *csu = snl;
            *snu = csl;
            *csv = snr;
            *snv = csr;
        }

    } else {
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        c = (*a2) * (*b3) - (*a3) * (*b2);

        dlasv2_(&a, &c, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabs(csr) >= fabs(snr) || fabs(csl) >= fabs(snl)) {
            ua21 = -snr * (*a1) + csr * (*a2);
            ua22r = csr * (*a3);

            vb21 = -snl * (*b1) + csl * (*b2);
            vb22r = csl * (*b3);

            aua21 = fabs(snr) * fabs(*a1) + fabs(csr) * fabs(*a2);
            avb21 = fabs(snl) * fabs(*b1) + fabs(csl) * fabs(*b2);

            if ((fabs(ua21) + fabs(ua22r)) != 0.0) {
                if (aua21 / (fabs(ua21) + fabs(ua22r)) <= avb21 / (fabs(vb21) + fabs(vb22r))) {
                    dlartg_(&ua22r, &ua21, csq, snq, &r);
                } else {
                    dlartg_(&vb22r, &vb21, csq, snq, &r);
                }
            } else {
                dlartg_(&vb22r, &vb21, csq, snq, &r);
            }

            *csu = csr;
            *snu = -snr;
            *csv = csl;
            *snv = -snl;

        } else {
            ua11 = csr * (*a1) + snr * (*a2);
            double ua12_val = snr * (*a3);

            vb11 = csl * (*b1) + snl * (*b2);
            double vb12_val = snl * (*b3);

            aua11 = fabs(csr) * fabs(*a1) + fabs(snr) * fabs(*a2);
            avb11 = fabs(csl) * fabs(*b1) + fabs(snl) * fabs(*b2);

            if ((fabs(ua11) + fabs(ua12_val)) != 0.0) {
                if (aua11 / (fabs(ua11) + fabs(ua12_val)) <= avb11 / (fabs(vb11) + fabs(vb12_val))) {
                    dlartg_(&ua12_val, &ua11, csq, snq, &r);
                } else {
                    dlartg_(&vb12_val, &vb11, csq, snq, &r);
                }
            } else {
                dlartg_(&vb12_val, &vb11, csq, snq, &r);
            }

            *csu = snr;
            *snu = csr;
            *csv = snl;
            *snv = csl;
        }
    }
}
