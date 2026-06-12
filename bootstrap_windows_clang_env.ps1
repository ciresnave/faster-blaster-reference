#!/usr/bin/env pwsh

[CmdletBinding()]
param(
    [string]$SourceDir = $PSScriptRoot,
    [string]$BuildDir = "build-extended",
    [string]$Generator = "Ninja",
    [string]$BuildType = "Release",
    [switch]$Configure
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

function Resolve-ExistingPath {
    param([string[]]$Candidates)

    foreach ($candidate in $Candidates) {
        if (-not [string]::IsNullOrWhiteSpace($candidate) -and (Test-Path $candidate)) {
            return (Resolve-Path $candidate).Path
        }
    }

    return $null
}

function Get-FirstExistingChildDirectory {
    param(
        [string]$Parent,
        [scriptblock]$Filter
    )

    if (-not $Parent -or -not (Test-Path $Parent)) {
        return $null
    }

    $children = Get-ChildItem -Path $Parent -Directory | Sort-Object Name -Descending
    foreach ($child in $children) {
        if (& $Filter $child.FullName) {
            return $child.FullName
        }
    }

    return $null
}

function Set-ProcessEnvironmentList {
    param(
        [Parameter(Mandatory = $true)]
        [string]$Name,

        [Parameter(Mandatory = $true)]
        [string[]]$Values
    )

    $ordered = [System.Collections.Generic.List[string]]::new()
    $seen = [System.Collections.Generic.HashSet[string]]::new([System.StringComparer]::OrdinalIgnoreCase)

    foreach ($value in $Values) {
        if ([string]::IsNullOrWhiteSpace($value)) {
            continue
        }

        $normalized = $value.TrimEnd('\\')
        if ($seen.Add($normalized)) {
            $ordered.Add($normalized)
        }
    }

    [System.Environment]::SetEnvironmentVariable($Name, ($ordered -join ';'), 'Process')
}

function Get-RequiredCommand {
    param([string]$Name)

    $command = Get-Command $Name -ErrorAction SilentlyContinue
    if (-not $command) {
        throw "Required command '$Name' was not found on PATH."
    }

    return $command.Source
}

function Get-VSWherePath {
    $command = Get-Command vswhere.exe -ErrorAction SilentlyContinue
    if ($command) {
        return $command.Source
    }

    $programFilesX86 = [System.Environment]::GetEnvironmentVariable('ProgramFiles(x86)', 'Process')
    $programFiles = [System.Environment]::GetEnvironmentVariable('ProgramFiles', 'Process')

    return Resolve-ExistingPath @(
        (Join-Path $programFilesX86 'Microsoft Visual Studio\Installer\vswhere.exe'),
        (Join-Path $programFiles 'Microsoft Visual Studio\Installer\vswhere.exe'),
        'C:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe'
    )
}

function Get-VSInstallPath {
    param([string]$VSWherePath)

    if (-not $VSWherePath) {
        return $null
    }

    $installPath = & $VSWherePath -latest -products * `
        -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 `
        -property installationPath

    if ([string]::IsNullOrWhiteSpace($installPath)) {
        return $null
    }

    return (Resolve-Path $installPath.Trim()).Path
}

function Get-MSVCPath {
    param([string]$VSInstallPath)

    if ($env:VCToolsInstallDir -and (Test-Path $env:VCToolsInstallDir)) {
        return (Resolve-Path $env:VCToolsInstallDir).Path.TrimEnd('\\')
    }

    if (-not $VSInstallPath) {
        return $null
    }

    return Get-FirstExistingChildDirectory -Parent (Join-Path $VSInstallPath 'VC\Tools\MSVC') -Filter {
        param($candidate)
        (Test-Path (Join-Path $candidate 'include')) -and (Test-Path (Join-Path $candidate 'lib\x64\libcmt.lib'))
    }
}

function Get-LLVMBinPath {
    param([string]$VSInstallPath)

    $clang = Get-Command clang.exe -ErrorAction SilentlyContinue
    $clangxx = Get-Command clang++.exe -ErrorAction SilentlyContinue
    if ($clang -and $clangxx) {
        return (Split-Path $clang.Source -Parent)
    }

    return Resolve-ExistingPath @(
        (Join-Path $VSInstallPath 'VC\Tools\Llvm\x64\bin'),
        (Join-Path ([System.Environment]::GetEnvironmentVariable('ProgramFiles', 'Process')) 'LLVM\bin'),
        'C:\Program Files\LLVM\bin'
    )
}

function Get-NinjaBinPath {
    param([string]$VSInstallPath)

    $ninja = Get-Command ninja.exe -ErrorAction SilentlyContinue
    if ($ninja) {
        return (Split-Path $ninja.Source -Parent)
    }

    return Resolve-ExistingPath @(
        (Join-Path $VSInstallPath 'Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja'),
        (Join-Path ([System.Environment]::GetEnvironmentVariable('ProgramFiles', 'Process')) 'CMake\bin')
    )
}

function Get-WindowsSdkRoot {
    if ($env:WindowsSdkDir -and (Test-Path $env:WindowsSdkDir)) {
        return (Resolve-Path $env:WindowsSdkDir).Path.TrimEnd('\\')
    }

    $programFilesX86 = [System.Environment]::GetEnvironmentVariable('ProgramFiles(x86)', 'Process')
    $programFiles = [System.Environment]::GetEnvironmentVariable('ProgramFiles', 'Process')

    return Resolve-ExistingPath @(
        (Join-Path $programFilesX86 'Windows Kits\10'),
        (Join-Path $programFiles 'Windows Kits\10'),
        'C:\Program Files (x86)\Windows Kits\10'
    )
}

function Get-WindowsSdkVersion {
    param([string]$WindowsSdkRoot)

    if ($env:WindowsSDKLibVersion) {
        return $env:WindowsSDKLibVersion.TrimEnd('\\')
    }

    if (-not $WindowsSdkRoot) {
        return $null
    }

    return Get-FirstExistingChildDirectory -Parent (Join-Path $WindowsSdkRoot 'Lib') -Filter {
        param($candidate)
        (Test-Path (Join-Path $candidate 'ucrt\x64')) -and (Test-Path (Join-Path $candidate 'um\x64'))
    } | ForEach-Object {
        Split-Path $_ -Leaf
    }
}

function Get-UCRTRoot {
    param([string]$WindowsSdkRoot)

    if ($env:UniversalCRTSdkDir -and (Test-Path $env:UniversalCRTSdkDir)) {
        return (Resolve-Path $env:UniversalCRTSdkDir).Path.TrimEnd('\\')
    }

    return $WindowsSdkRoot
}

function Get-UCRTVersion {
    param([string]$WindowsSdkVersion)

    if ($env:UCRTVersion) {
        return $env:UCRTVersion.TrimEnd('\\')
    }

    return $WindowsSdkVersion
}

function Assert-PathsExist {
    param([hashtable[]]$Checks)

    $missing = @()
    foreach ($check in $Checks) {
        if (-not (Test-Path $check.Path)) {
            $missing += ("{0}: {1}" -f $check.Name, $check.Path)
        }
    }

    if ($missing.Count -gt 0) {
        $message = @(
            'Windows Clang environment bootstrap failed.',
            'Missing components:',
            ($missing | ForEach-Object { "  - $_" }),
            'Install LLVM, Ninja, Visual Studio Build Tools (Desktop development with C++), and the Windows SDK,',
            'or set VCToolsInstallDir / WindowsSdkDir / WindowsSDKLibVersion / UniversalCRTSdkDir / UCRTVersion explicitly.'
        ) -join [Environment]::NewLine
        throw $message
    }
}

$SourceDir = (Resolve-Path $SourceDir).Path
$BuildDirPath = if ([System.IO.Path]::IsPathRooted($BuildDir)) {
    $BuildDir
} else {
    Join-Path $SourceDir $BuildDir
}

$cmakePath = Get-RequiredCommand -Name 'cmake'
$vswherePath = Get-VSWherePath
$vsInstallPath = Get-VSInstallPath -VSWherePath $vswherePath
$msvcPath = Get-MSVCPath -VSInstallPath $vsInstallPath
$llvmBinPath = Get-LLVMBinPath -VSInstallPath $vsInstallPath
$ninjaBinPath = if ($Generator -eq 'Ninja') { Get-NinjaBinPath -VSInstallPath $vsInstallPath } else { $null }
$windowsSdkRoot = Get-WindowsSdkRoot
$windowsSdkVersion = Get-WindowsSdkVersion -WindowsSdkRoot $windowsSdkRoot
$ucrtRoot = Get-UCRTRoot -WindowsSdkRoot $windowsSdkRoot
$ucrtVersion = Get-UCRTVersion -WindowsSdkVersion $windowsSdkVersion

$clangPath = if ($llvmBinPath) { Join-Path $llvmBinPath 'clang.exe' } else { $null }

$msvcInclude = if ($msvcPath) { Join-Path $msvcPath 'include' } else { $null }
$msvcLib = if ($msvcPath) { Join-Path $msvcPath 'lib\x64' } else { $null }
$ucrtInclude = if ($ucrtRoot -and $ucrtVersion) { Join-Path $ucrtRoot (Join-Path 'Include' (Join-Path $ucrtVersion 'ucrt')) } else { $null }
$sharedInclude = if ($windowsSdkRoot -and $windowsSdkVersion) { Join-Path $windowsSdkRoot (Join-Path 'Include' (Join-Path $windowsSdkVersion 'shared')) } else { $null }
$umInclude = if ($windowsSdkRoot -and $windowsSdkVersion) { Join-Path $windowsSdkRoot (Join-Path 'Include' (Join-Path $windowsSdkVersion 'um')) } else { $null }
$winrtInclude = if ($windowsSdkRoot -and $windowsSdkVersion) { Join-Path $windowsSdkRoot (Join-Path 'Include' (Join-Path $windowsSdkVersion 'winrt')) } else { $null }
$cppwinrtInclude = if ($windowsSdkRoot -and $windowsSdkVersion) { Join-Path $windowsSdkRoot (Join-Path 'Include' (Join-Path $windowsSdkVersion 'cppwinrt')) } else { $null }
$ucrtLib = if ($ucrtRoot -and $ucrtVersion) { Join-Path $ucrtRoot (Join-Path 'Lib' (Join-Path $ucrtVersion 'ucrt\x64')) } else { $null }
$umLib = if ($windowsSdkRoot -and $windowsSdkVersion) { Join-Path $windowsSdkRoot (Join-Path 'Lib' (Join-Path $windowsSdkVersion 'um\x64')) } else { $null }

Assert-PathsExist @(
    @{ Name = 'cmake'; Path = $cmakePath },
    @{ Name = 'clang.exe'; Path = $clangPath },
    @{ Name = 'MSVC include'; Path = $msvcInclude },
    @{ Name = 'MSVC x64 libraries'; Path = $msvcLib },
    @{ Name = 'UCRT headers'; Path = $ucrtInclude },
    @{ Name = 'Windows SDK shared headers'; Path = $sharedInclude },
    @{ Name = 'Windows SDK UM headers'; Path = $umInclude },
    @{ Name = 'Windows SDK WinRT headers'; Path = $winrtInclude },
    @{ Name = 'UCRT x64 libraries'; Path = $ucrtLib },
    @{ Name = 'Windows SDK UM x64 libraries'; Path = $umLib }
)

if ($Generator -eq 'Ninja' -and -not $ninjaBinPath) {
    throw "Ninja generator requested but ninja.exe was not found on PATH or in the Visual Studio CMake tools directory."
}

$includePaths = @($msvcInclude, $ucrtInclude, $sharedInclude, $umInclude, $winrtInclude)
if ($cppwinrtInclude -and (Test-Path $cppwinrtInclude)) {
    $includePaths += $cppwinrtInclude
}

$libPaths = @($msvcLib, $ucrtLib, $umLib)

Set-ProcessEnvironmentList -Name 'PATH' -Values @($llvmBinPath, $ninjaBinPath, [Environment]::GetEnvironmentVariable('PATH', 'Process'))
Set-ProcessEnvironmentList -Name 'INCLUDE' -Values @($includePaths + @([Environment]::GetEnvironmentVariable('INCLUDE', 'Process')))
Set-ProcessEnvironmentList -Name 'LIB' -Values @($libPaths + @([Environment]::GetEnvironmentVariable('LIB', 'Process')))

[System.Environment]::SetEnvironmentVariable('VCToolsInstallDir', $msvcPath, 'Process')
[System.Environment]::SetEnvironmentVariable('UniversalCRTSdkDir', $ucrtRoot, 'Process')
[System.Environment]::SetEnvironmentVariable('UCRTVersion', $ucrtVersion, 'Process')
[System.Environment]::SetEnvironmentVariable('WindowsSdkDir', $windowsSdkRoot, 'Process')
[System.Environment]::SetEnvironmentVariable('WindowsSDKLibVersion', $windowsSdkVersion, 'Process')
[System.Environment]::SetEnvironmentVariable('CC', $null, 'Process')
[System.Environment]::SetEnvironmentVariable('CXX', $null, 'Process')

Write-Host ''
Write-Host 'Windows Clang environment configured.' -ForegroundColor Green
Write-Host "  LLVM bin:        $llvmBinPath" -ForegroundColor Cyan
Write-Host "  Ninja bin:       $ninjaBinPath" -ForegroundColor Cyan
Write-Host "  MSVC tools:      $msvcPath" -ForegroundColor Cyan
Write-Host "  Windows SDK:     $windowsSdkRoot" -ForegroundColor Cyan
Write-Host "  SDK version:     $windowsSdkVersion" -ForegroundColor Cyan
Write-Host "  UCRT version:    $ucrtVersion" -ForegroundColor Cyan
Write-Host "  Source dir:      $SourceDir" -ForegroundColor Cyan
Write-Host "  Build dir:       $BuildDirPath" -ForegroundColor Cyan

if ($Configure) {
    $cmakeArgs = @(
        '-S', $SourceDir,
        '-B', $BuildDirPath,
        '-G', $Generator,
        "-DCMAKE_C_COMPILER=$clangPath"
    )

    if ($Generator -eq 'Ninja' -and $BuildType) {
        $cmakeArgs += "-DCMAKE_BUILD_TYPE=$BuildType"
    }

    Write-Host ''
    Write-Host 'Running CMake configure...' -ForegroundColor Yellow
    & $cmakePath @cmakeArgs
    exit $LASTEXITCODE
}

Write-Host ''
Write-Host 'CMake was not run. Use -Configure to configure immediately, or dot-source the script to keep the environment in your current shell:' -ForegroundColor Yellow
Write-Host '  . .\bootstrap_windows_clang_env.ps1' -ForegroundColor Yellow
