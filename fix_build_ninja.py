import re
import os

os.chdir(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build-extended")

# Read the build.ninja file
with open('build.ninja', 'r') as f:
    content = f.read()

original_size = len(content)

# Remove all problematic linker flags
content = re.sub(r'\s*-Wl,--out-implib,[^\s]+', '', content)
content = re.sub(r'\s*\$TARGET_IMPLIB', '', content)
content = re.sub(r'\s*-Wl,--major-image-version[^\s]*', '', content)
content = re.sub(r'\s*-Wl,--minor-image-version[^\s]*', '', content) 
content = re.sub(r'\s+\s+', ' ', content)  # Clean up double spaces

# Write back
with open('build.ninja', 'w') as f:
    f.write(content)

print(f"✅ Fixed build.ninja - removed DLL/import lib references ({original_size} → {len(content)} bytes)")

