/* CUNMLQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cunmlq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmlq: no-underscore C alias for Fortran-convention cunmlq_ */
void cunmlq(int *info) {
    cunmlq_(info);
}
