/**
 * @file zlags2.c
 * @brief ZLAGS2 - Compute 2-by-2 unitary matrices U, V, Q (complex double)
 *
 * Computes 2-by-2 unitary matrices U, V, Q such that the rows of
 * transformed A = U^H * A * Q and B = V^H * B * Q are parallel.
 *
 * Note: A1, A3, B1, B3 are real. A2, B2 are complex.
 *       CSU, CSV, CSQ are real. SNU, SNV, SNQ are complex.
 */
#include <blas_reference.h>
#include <math.h>

extern void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax, double *snr, double *csr,
                    double *snl, double *csl);
extern void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn,
                    double _Complex *r);

static double abs1z(double _Complex z) {
    return fabs(__real__ z) + fabs(__imag__ z);
}

LAPACK_AUX FBR_EXPORT void zlags2_(int *upper, double *a1, double _Complex *a2, double *a3, double *b1,
                                   double _Complex *b2, double *b3, double *csu, double _Complex *snu, double *csv,
                                   double _Complex *snv, double *csq, double _Complex *snq) {
    double a, d, fb, fc;
    double s1, s2, snr, csr, snl, csl;
    double ua11r, ua22r, vb11r, vb22r;
    double aua12, avb12, aua22, avb22, aua21, avb21, aua11, avb11;
    double _Complex b_val, c_val, d1;
    double _Complex ua12, ua21, ua22, ua11;
    double _Complex vb12, vb21, vb22, vb11;
    double _Complex r;

    if (*upper) {
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        b_val = (*a2) * (*b1) - (*a1) * (*b2);
        fb = cabs(b_val);

        d1 = 1.0;
        if (fb != 0.0)
            d1 = b_val / fb;

        dlasv2_(&a, &fb, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabs(csl) >= fabs(snl) || fabs(csr) >= fabs(snr)) {
            ua11r = csl * (*a1);
            ua12 = csl * (*a2) + d1 * snl * (*a3);

            vb11r = csr * (*b1);
            vb12 = csr * (*b2) + d1 * snr * (*b3);

            aua12 = fabs(csl) * abs1z(*a2) + fabs(snl) * fabs(*a3);
            avb12 = fabs(csr) * abs1z(*b2) + fabs(snr) * fabs(*b3);

            if ((fabs(ua11r) + abs1z(ua12)) == 0.0) {
                double _Complex neg_vb11r = -vb11r;
                double _Complex conj_vb12;
                __real__ conj_vb12 = __real__ vb12;
                __imag__ conj_vb12 = -__imag__ vb12;
                zlartg_(&neg_vb11r, &conj_vb12, csq, snq, &r);
            } else if ((fabs(vb11r) + abs1z(vb12)) == 0.0) {
                double _Complex neg_ua11r = -ua11r;
                double _Complex conj_ua12;
                __real__ conj_ua12 = __real__ ua12;
                __imag__ conj_ua12 = -__imag__ ua12;
                zlartg_(&neg_ua11r, &conj_ua12, csq, snq, &r);
            } else if (aua12 / (fabs(ua11r) + abs1z(ua12)) <= avb12 / (fabs(vb11r) + abs1z(vb12))) {
                double _Complex neg_ua11r = -ua11r;
                double _Complex conj_ua12;
                __real__ conj_ua12 = __real__ ua12;
                __imag__ conj_ua12 = -__imag__ ua12;
                zlartg_(&neg_ua11r, &conj_ua12, csq, snq, &r);
            } else {
                double _Complex neg_vb11r = -vb11r;
                double _Complex conj_vb12;
                __real__ conj_vb12 = __real__ vb12;
                __imag__ conj_vb12 = -__imag__ vb12;
                zlartg_(&neg_vb11r, &conj_vb12, csq, snq, &r);
            }

            *csu = csl;
            *snu = -d1 * snl;
            *csv = csr;
            *snv = -d1 * snr;

        } else {
            double _Complex conj_d1;
            __real__ conj_d1 = __real__ d1;
            __imag__ conj_d1 = -__imag__ d1;

            ua21 = -conj_d1 * snl * (*a1);
            ua22 = -conj_d1 * snl * (*a2) + csl * (*a3);

            vb21 = -conj_d1 * snr * (*b1);
            vb22 = -conj_d1 * snr * (*b2) + csr * (*b3);

            aua22 = fabs(snl) * abs1z(*a2) + fabs(csl) * fabs(*a3);
            avb22 = fabs(snr) * abs1z(*b2) + fabs(csr) * fabs(*b3);

            if ((abs1z(ua21) + abs1z(ua22)) == 0.0) {
                double _Complex conj_vb21;
                __real__ conj_vb21 = __real__ vb21;
                __imag__ conj_vb21 = -__imag__ vb21;
                double _Complex neg_conj_vb21 = -conj_vb21;
                double _Complex conj_vb22;
                __real__ conj_vb22 = __real__ vb22;
                __imag__ conj_vb22 = -__imag__ vb22;
                zlartg_(&neg_conj_vb21, &conj_vb22, csq, snq, &r);
            } else if ((abs1z(vb21) + abs1z(vb22)) == 0.0) {
                double _Complex conj_ua21;
                __real__ conj_ua21 = __real__ ua21;
                __imag__ conj_ua21 = -__imag__ ua21;
                double _Complex neg_conj_ua21 = -conj_ua21;
                double _Complex conj_ua22;
                __real__ conj_ua22 = __real__ ua22;
                __imag__ conj_ua22 = -__imag__ ua22;
                zlartg_(&neg_conj_ua21, &conj_ua22, csq, snq, &r);
            } else if (aua22 / (abs1z(ua21) + abs1z(ua22)) <= avb22 / (abs1z(vb21) + abs1z(vb22))) {
                double _Complex conj_ua21;
                __real__ conj_ua21 = __real__ ua21;
                __imag__ conj_ua21 = -__imag__ ua21;
                double _Complex neg_conj_ua21 = -conj_ua21;
                double _Complex conj_ua22;
                __real__ conj_ua22 = __real__ ua22;
                __imag__ conj_ua22 = -__imag__ ua22;
                zlartg_(&neg_conj_ua21, &conj_ua22, csq, snq, &r);
            } else {
                double _Complex conj_vb21;
                __real__ conj_vb21 = __real__ vb21;
                __imag__ conj_vb21 = -__imag__ vb21;
                double _Complex neg_conj_vb21 = -conj_vb21;
                double _Complex conj_vb22;
                __real__ conj_vb22 = __real__ vb22;
                __imag__ conj_vb22 = -__imag__ vb22;
                zlartg_(&neg_conj_vb21, &conj_vb22, csq, snq, &r);
            }

            *csu = snl;
            *snu = d1 * csl;
            *csv = snr;
            *snv = d1 * csr;
        }

    } else {
        a = (*a1) * (*b3);
        d = (*a3) * (*b1);
        c_val = (*a2) * (*b3) - (*a3) * (*b2);
        fc = cabs(c_val);

        d1 = 1.0;
        if (fc != 0.0)
            d1 = c_val / fc;

        dlasv2_(&a, &fc, &d, &s1, &s2, &snr, &csr, &snl, &csl);

        if (fabs(csr) >= fabs(snr) || fabs(csl) >= fabs(snl)) {
            ua21 = -d1 * snr * (*a1) + csr * (*a2);
            ua22r = csr * (*a3);

            vb21 = -d1 * snl * (*b1) + csl * (*b2);
            vb22r = csl * (*b3);

            aua21 = fabs(snr) * fabs(*a1) + fabs(csr) * abs1z(*a2);
            avb21 = fabs(snl) * fabs(*b1) + fabs(csl) * abs1z(*b2);

            if ((abs1z(ua21) + fabs(ua22r)) == 0.0) {
                double _Complex vb22r_c = vb22r;
                zlartg_(&vb22r_c, &vb21, csq, snq, &r);
            } else if ((abs1z(vb21) + fabs(vb22r)) == 0.0) {
                double _Complex ua22r_c = ua22r;
                zlartg_(&ua22r_c, &ua21, csq, snq, &r);
            } else if (aua21 / (abs1z(ua21) + fabs(ua22r)) <= avb21 / (abs1z(vb21) + fabs(vb22r))) {
                double _Complex ua22r_c = ua22r;
                zlartg_(&ua22r_c, &ua21, csq, snq, &r);
            } else {
                double _Complex vb22r_c = vb22r;
                zlartg_(&vb22r_c, &vb21, csq, snq, &r);
            }

            double _Complex conj_d1;
            __real__ conj_d1 = __real__ d1;
            __imag__ conj_d1 = -__imag__ d1;

            *csu = csr;
            *snu = -conj_d1 * snr;
            *csv = csl;
            *snv = -conj_d1 * snl;

        } else {
            double _Complex conj_d1;
            __real__ conj_d1 = __real__ d1;
            __imag__ conj_d1 = -__imag__ d1;

            ua11 = csr * (*a1) + conj_d1 * snr * (*a2);
            double _Complex ua12_val = conj_d1 * snr * (*a3);

            vb11 = csl * (*b1) + conj_d1 * snl * (*b2);
            double _Complex vb12_val = conj_d1 * snl * (*b3);

            aua11 = fabs(csr) * fabs(*a1) + fabs(snr) * abs1z(*a2);
            avb11 = fabs(csl) * fabs(*b1) + fabs(snl) * abs1z(*b2);

            if ((abs1z(ua11) + abs1z(ua12_val)) == 0.0) {
                zlartg_(&vb12_val, &vb11, csq, snq, &r);
            } else if ((abs1z(vb11) + abs1z(vb12_val)) == 0.0) {
                zlartg_(&ua12_val, &ua11, csq, snq, &r);
            } else if (aua11 / (abs1z(ua11) + abs1z(ua12_val)) <= avb11 / (abs1z(vb11) + abs1z(vb12_val))) {
                zlartg_(&ua12_val, &ua11, csq, snq, &r);
            } else {
                zlartg_(&vb12_val, &vb11, csq, snq, &r);
            }

            *csu = snr;
            *snu = conj_d1 * csr;
            *csv = snl;
            *snv = conj_d1 * csl;
        }
    }
}