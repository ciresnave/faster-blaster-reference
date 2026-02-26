/* CTGSNA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctgsna_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsna: no-underscore C alias for Fortran-convention ctgsna_ */
void ctgsna(int *info) {
    ctgsna_(info);
}
