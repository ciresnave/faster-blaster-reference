import glob
import os

for f in glob.glob('src/lapack/auxiliary/*.c'):
    with open(f, 'rb') as fh:
        raw = fh.read()
    
    raw = raw.replace(b'\xef\xbb\xbf', b'')
    content = raw.decode('utf-8', errors='replace')
    
    if ('FBR_EXPORT' in content and 
        'blas_reference.h' not in content and 
        'fbr_export.h' not in content):
        
        print('Fixing: ' + os.path.basename(f))
        lines = content.split('\n')
        new_lines = []
        added = False
        for line in lines:
            if line.startswith('#include') and not added:
                new_lines.append(line)
                new_lines.append('#include <fbr_export.h>')
                added = True
            else:
                new_lines.append(line)
        
        if not added:
            new_lines = ['#include <fbr_export.h>'] + lines
        
        new_content = '\n'.join(new_lines)
        with open(f, 'wb') as fh:
            fh.write(new_content.encode('utf-8'))

print('Done')
