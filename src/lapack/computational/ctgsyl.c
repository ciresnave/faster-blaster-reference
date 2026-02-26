/* CTGSYL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctgsyl_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsyl: no-underscore C alias for Fortran-convention ctgsyl_ */
void ctgsyl(int *info) {
    ctgsyl_(info);
}
