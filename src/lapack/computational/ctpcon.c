/* CTPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctpcon: no-underscore C alias for Fortran-convention ctpcon_ */
void ctpcon(int *info) {
    ctpcon_(info);
}
