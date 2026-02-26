/* CTBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctbcon: no-underscore C alias for Fortran-convention ctbcon_ */
void ctbcon(int *info) {
    ctbcon_(info);
}
