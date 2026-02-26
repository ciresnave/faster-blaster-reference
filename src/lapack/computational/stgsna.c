/* STGSNA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stgsna_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgsna: no-underscore C alias for Fortran-convention stgsna_ */
void stgsna(int *info) {
    stgsna_(info);
}
