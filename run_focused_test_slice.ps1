#!/usr/bin/env pwsh
[CmdletBinding()]
param(
    [string]$BuildRoot = $PSScriptRoot,
    [string[]]$Targets = @(),
    [string]$Manifest,
    [string]$LogDir,
    [switch]$SkipBuild,
    [switch]$ContinueOnFailure
)

$ErrorActionPreference = 'Stop'

function ConvertTo-TestSpec {
    param(
        [Parameter(Mandatory)]
        [string]$Token
    )

    $trimmed = $Token.Trim()
    if ([string]::IsNullOrWhiteSpace($trimmed)) {
        throw 'Empty test token is not allowed.'
    }

    $relativePath = $null
    $leafName = $trimmed
    if ($trimmed.Contains('/') -or $trimmed.Contains('\')) {
        $relativePath = $trimmed.Replace('/', '\')
        $leafName = [System.IO.Path]::GetFileName($relativePath)
    }

    if ($leafName.EndsWith('.exe', [System.StringComparison]::OrdinalIgnoreCase)) {
        $exeName = $leafName
        $targetName = [System.IO.Path]::GetFileNameWithoutExtension($leafName)
    }
    elseif ($leafName.StartsWith('test_', [System.StringComparison]::OrdinalIgnoreCase)) {
        $targetName = $leafName
        $exeName = $leafName + '.exe'
    }
    else {
        $targetName = 'test_' + $leafName
        $exeName = $targetName + '.exe'
    }

    [pscustomobject]@{
        InputToken = $trimmed
        RelativePath = $relativePath
        TargetName = $targetName
        ExeName = $exeName
    }
}

function Resolve-TestExecutable {
    param(
        [Parameter(Mandatory)]
        [pscustomobject]$Spec,
        [Parameter(Mandatory)]
        [string]$Root
    )

    if ($Spec.RelativePath) {
        $explicitPath = Join-Path $Root $Spec.RelativePath
        if (Test-Path $explicitPath) {
            return (Resolve-Path $explicitPath).Path
        }
    }

    $testsRoot = Join-Path $Root 'tests'
    if (-not (Test-Path $testsRoot)) {
        return $null
    }

    $match = Get-ChildItem -Path $testsRoot -Recurse -File -Filter $Spec.ExeName |
        Sort-Object FullName |
        Select-Object -First 1

    if ($null -eq $match) {
        return $null
    }

    $match.FullName
}

function Write-RunSummary {
    param(
        [Parameter(Mandatory)]
        [string]$Directory,
        [Parameter(Mandatory)]
        [int]$BuildExitCode,
        [Parameter(Mandatory)]
        [object[]]$Results
    )

    $summaryJsonPath = Join-Path $Directory 'summary.json'
    $summaryTextPath = Join-Path $Directory 'summary.txt'
    $passed = @($Results | Where-Object { $_.exitCode -eq 0 }).Count
    $failed = @($Results | Where-Object { $_.exitCode -ne 0 }).Count

    $summaryObject = [pscustomobject]@{
        buildExitCode = $BuildExitCode
        passed = $passed
        failed = $failed
        generatedAt = (Get-Date).ToString('s')
        results = $Results
    }

    $summaryObject | ConvertTo-Json -Depth 5 | Set-Content -Path $summaryJsonPath

    $lines = @(
        "buildExitCode=$BuildExitCode",
        "passed=$passed",
        "failed=$failed"
    )

    foreach ($result in $Results) {
        $lines += ('{0} exit={1} durationSeconds={2} executable={3} log={4}' -f
            $result.target,
            $result.exitCode,
            $result.durationSeconds,
            $result.executable,
            $result.logFile)
    }

    Set-Content -Path $summaryTextPath -Value $lines
}

if (-not $LogDir) {
    $timestamp = Get-Date -Format 'yyyyMMdd-HHmmss'
    $LogDir = Join-Path $PSScriptRoot ('external-test-logs\run-' + $timestamp)
}

if (-not (Test-Path $BuildRoot)) {
    throw "Build root not found: $BuildRoot"
}

New-Item -ItemType Directory -Path $LogDir -Force | Out-Null

$tokens = New-Object System.Collections.Generic.List[string]
if ($Manifest) {
    if (-not (Test-Path $Manifest)) {
        throw "Manifest not found: $Manifest"
    }

    foreach ($line in Get-Content $Manifest) {
        $trimmed = $line.Trim()
        if (-not [string]::IsNullOrWhiteSpace($trimmed) -and -not $trimmed.StartsWith('#')) {
            $tokens.Add($trimmed)
        }
    }
}

foreach ($target in $Targets) {
    if (-not [string]::IsNullOrWhiteSpace($target)) {
        $tokens.Add($target)
    }
}

if ($tokens.Count -eq 0) {
    throw 'Provide at least one test via -Targets or -Manifest.'
}

$specs = @($tokens | ForEach-Object { ConvertTo-TestSpec -Token $_ })
$buildTargets = @($specs | Select-Object -ExpandProperty TargetName -Unique)
$results = New-Object System.Collections.Generic.List[object]
$buildExitCode = 0

Push-Location $BuildRoot
try {
    if (-not $SkipBuild) {
        $buildLog = Join-Path $LogDir 'build.log'
        & ninja @buildTargets *>&1 | Tee-Object -FilePath $buildLog
        $buildExitCode = $LASTEXITCODE
        if ($buildExitCode -ne 0) {
            Write-RunSummary -Directory $LogDir -BuildExitCode $buildExitCode -Results $results.ToArray()
            exit $buildExitCode
        }
    }

    foreach ($spec in $specs) {
        $resolvedExe = Resolve-TestExecutable -Spec $spec -Root $BuildRoot
        if ($null -eq $resolvedExe) {
            $missingResult = [pscustomobject]@{
                target = $spec.TargetName
                executable = $null
                exitCode = -1
                durationSeconds = 0
                logFile = $null
            }
            $results.Add($missingResult)

            if (-not $ContinueOnFailure) {
                break
            }

            continue
        }

        $safeTargetName = $spec.TargetName -replace '[^A-Za-z0-9._-]', '_'
        $testLog = Join-Path $LogDir ($safeTargetName + '.log')
        $start = Get-Date
        & $resolvedExe *>&1 | Tee-Object -FilePath $testLog
        $exitCode = $LASTEXITCODE
        $durationSeconds = [math]::Round(((Get-Date) - $start).TotalSeconds, 3)

        $results.Add([pscustomobject]@{
            target = $spec.TargetName
            executable = $resolvedExe
            exitCode = $exitCode
            durationSeconds = $durationSeconds
            logFile = $testLog
        })

        if ($exitCode -ne 0 -and -not $ContinueOnFailure) {
            break
        }
    }
}
finally {
    Pop-Location
}

Write-RunSummary -Directory $LogDir -BuildExitCode $buildExitCode -Results $results.ToArray()

$failedResults = @($results | Where-Object { $_.exitCode -ne 0 })
if ($failedResults.Count -gt 0) {
    exit 1
}

exit 0