@echo off
REM Build orchestration batch script
setlocal enabledelayedexpansion

cd /d "c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\build"

echo [1/4] Cleaning build directory...
for /d %%x in (*) do @rd /s /q "%%x"
for /f %%x in ('dir /b') do @del /q "%%x" 2>nul

echo [2/4] Configuring CMake...
cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release
if errorlevel 1 (
    echo CMake failed with error %errorlevel%
    exit /b 1
)

echo [3/4] Patching build.ninja to remove Windows linker flags...
python3 -c "
import re
with open('build.ninja', 'r') as f:
    content = f.read()

before = len(re.findall(r'-Wl,--out-implib', content))
content = re.sub(r'\s*-Wl,--out-implib,[^\s]+', '', content)
content = re.sub(r'\s*-Wl,--major-image-version[^\s]*', '', content)
content = re.sub(r'\s*-Wl,--minor-image-version[^\s]*', '', content)
with open('build.ninja', 'w') as f:
    f.write(content)
    
after = len(re.findall(r'-Wl,--out-implib', content))
print(f'Removed {before} linker flag instances (now {after} remaining)')
"

echo [4/4] Building test_blas_level1_extended...
ninja test_blas_level1_extended
if errorlevel 1 (
    echo Build failed with error %errorlevel%
    echo.
    echo Last 30 lines of output:
    ninja test_blas_level1_extended 2>&1 | tail -30
    exit /b 1
) else (
    echo.
    echo SUCCESS! Executable created:
    dir /B test_blas_level1_extended.exe
)

endlocal

