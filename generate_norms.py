"""
Bulk generate remaining auxiliary LAPACK operations
"""

import os

# Base directory
base_dir = "src/lapack/auxiliary"
os.makedirs(base_dir, exist_ok=True)

# Templates for common auxiliary operations

# Template for LANGT (tridiagonal matrix norms)
langt_template = '''/**
 * {name} - Return norm of tridiagonal matrix ({desc})
 */

#include <math.h>

{return_type} {name}_(char *norm, int *n, {dtype} *dl, {dtype} *d, {dtype} *du) {{
    int nn = *n;
    {return_type} value = 0.0{suffix};
    char norm_type = *norm;
    
    if (nn <= 0) return value;
    
    if (norm_type == 'M' || norm_type == 'm') {{
        /* Max absolute value */
        for (int i = 0; i < nn - 1; i++) {{
            {return_type} temp = {fabs}(dl[i]);
            if (temp > value) value = temp;
        }}
        for (int i = 0; i < nn; i++) {{
            {return_type} temp = {fabs}(d[i]);
            if (temp > value) value = temp;
        }}
        for (int i = 0; i < nn - 1; i++) {{
            {return_type} temp = {fabs}(du[i]);
            if (temp > value) value = temp;
        }}
    }} else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o') {{
        /* One norm */
        if (nn == 1) {{
            value = {fabs}(d[0]);
        }} else {{
            value = {fabs}(d[0]) + {fabs}(du[0]);
            {return_type} temp = {fabs}(d[nn - 1]) + {fabs}(dl[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {{
                temp = {fabs}(d[i]) + {fabs}(dl[i - 1]) + {fabs}(du[i]);
                if (temp > value) value = temp;
            }}
        }}
    }} else if (norm_type == 'I' || norm_type == 'i') {{
        /* Infinity norm (same as one norm for symmetric tridiagonal) */
        if (nn == 1) {{
            value = {fabs}(d[0]);
        }} else {{
            value = {fabs}(d[0]) + {fabs}(du[0]);
            {return_type} temp = {fabs}(d[nn - 1]) + {fabs}(dl[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {{
                temp = {fabs}(d[i]) + {fabs}(dl[i - 1]) + {fabs}(du[i]);
                if (temp > value) value = temp;
            }}
        }}
    }} else if (norm_type == 'F' || norm_type == 'f' || norm_type == 'E' || norm_type == 'e') {{
        /* Frobenius norm */
        {return_type} scale = 0.0{suffix}, sum = 1.0{suffix};
        for (int i = 0; i < nn - 1; i++) {{
            {return_type} absval = {fabs}(dl[i]);
            if (absval > 0.0{suffix}) {{
                if (scale < absval) {{
                    sum = 1.0{suffix} + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                }} else {{
                    sum += (absval / scale) * (absval / scale);
                }}
            }}
        }}
        for (int i = 0; i < nn; i++) {{
            {return_type} absval = {fabs}(d[i]);
            if (absval > 0.0{suffix}) {{
                if (scale < absval) {{
                    sum = 1.0{suffix} + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                }} else {{
                    sum += (absval / scale) * (absval / scale);
                }}
            }}
        }}
        for (int i = 0; i < nn - 1; i++) {{
            {return_type} absval = {fabs}(du[i]);
            if (absval > 0.0{suffix}) {{
                if (scale < absval) {{
                    sum = 1.0{suffix} + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                }} else {{
                    sum += (absval / scale) * (absval / scale);
                }}
            }}
        }}
        value = scale * {sqrt}(sum);
    }}
    
    return value;
}}
'''

# Template for LANST (symmetric tridiagonal norms)
lanst_template = '''/**
 * {name} - Return norm of symmetric tridiagonal matrix ({desc})
 */

#include <math.h>

{return_type} {name}_(char *norm, int *n, {dtype} *d, {dtype} *e) {{
    int nn = *n;
    {return_type} value = 0.0{suffix};
    char norm_type = *norm;
    
    if (nn <= 0) return value;
    
    if (norm_type == 'M' || norm_type == 'm') {{
        /* Max absolute value */
        for (int i = 0; i < nn; i++) {{
            {return_type} temp = {fabs}(d[i]);
            if (temp > value) value = temp;
        }}
        for (int i = 0; i < nn - 1; i++) {{
            {return_type} temp = {fabs}(e[i]);
            if (temp > value) value = temp;
        }}
    }} else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o' || norm_type == 'I' || norm_type == 'i') {{
        /* One/Infinity norm */
        if (nn == 1) {{
            value = {fabs}(d[0]);
        }} else {{
            value = {fabs}(d[0]) + {fabs}(e[0]);
            {return_type} temp = {fabs}(d[nn - 1]) + {fabs}(e[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {{
                temp = {fabs}(d[i]) + {fabs}(e[i - 1]) + {fabs}(e[i]);
                if (temp > value) value = temp;
            }}
        }}
    }} else if (norm_type == 'F' || norm_type == 'f' || norm_type == 'E' || norm_type == 'e') {{
        /* Frobenius norm */
        {return_type} scale = 0.0{suffix}, sum = 1.0{suffix};
        for (int i = 0; i < nn; i++) {{
            {return_type} absval = {fabs}(d[i]);
            if (absval > 0.0{suffix}) {{
                if (scale < absval) {{
                    sum = 1.0{suffix} + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                }} else {{
                    sum += (absval / scale) * (absval / scale);
                }}
            }}
        }}
        for (int i = 0; i < nn - 1; i++) {{
            {return_type} absval = {fabs}(e[i]);
            if (absval > 0.0{suffix}) {{
                if (scale < absval) {{
                    sum = 1.0{suffix} + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                }} else {{
                    sum += (absval / scale) * (absval / scale);
                }}
            }}
        }}
        value = scale * {sqrt}(sum);
    }}
    
    return value;
}}
'''

# Precision configurations
configs = {
    's': {'dtype': 'float', 'return_type': 'float', 'fabs': 'fabsf', 'sqrt': 'sqrtf', 'suffix': 'f', 'desc': 'single precision'},
    'd': {'dtype': 'double', 'return_type': 'double', 'fabs': 'fabs', 'sqrt': 'sqrt', 'suffix': '', 'desc': 'double precision'},
    'c': {'dtype': 'float _Complex', 'return_type': 'float', 'fabs': 'cabsf', 'sqrt': 'sqrtf', 'suffix': 'f', 'desc': 'complex single'},
    'z': {'dtype': 'double _Complex', 'return_type': 'double', 'fabs': 'cabs', 'sqrt': 'sqrt', 'suffix': '', 'desc': 'complex double'},
}

# Generate LANGT operations
for prefix in ['s', 'd', 'c', 'z']:
    config = configs[prefix]
    name = f"{prefix}langt"
    code = langt_template.format(name=name, **config)
    with open(f"{base_dir}/{name}.c", 'w') as f:
        f.write(code)
    print(f"Generated {name}.c")

# Generate LANST operations (real only)
for prefix in ['s', 'd']:
    config = configs[prefix]
    name = f"{prefix}lanst"
    code = lanst_template.format(name=name, **config)
    with open(f"{base_dir}/{name}.c", 'w') as f:
        f.write(code)
    print(f"Generated {name}.c")

print(f"Generated {4 + 2} LANG* operations")
