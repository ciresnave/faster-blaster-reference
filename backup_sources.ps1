#!/usr/bin/env pwsh
<#
.SYNOPSIS
Create timestamped backup copies of entire source directories before scripted changes
Prevents data loss from automation failures
.EXAMPLE
.\backup_sources.ps1 -Timestamp
Creates backup with current timestamp in directory name
#>

param(
    [switch]$Timestamp = $true,
    [string]$BackupDir = "./backups"
)

function Create-Backup {
    param(
        [string]$SourceDir,
        [string]$BackupParent
    )
    
    $timeStamp = if ($Timestamp) { (Get-Date -Format "yyyy-MM-dd_HHmmss") } else { "latest" }
    $backupName = "$(Split-Path $SourceDir -Leaf)_backup_$timeStamp"
    $backupPath = Join-Path $BackupParent $backupName
    
    # Create backup parent if needed
    if (-not (Test-Path $BackupParent)) {
        New-Item -ItemType Directory -Path $BackupParent -Force | Out-Null
        Write-Host "Created backup directory: $BackupParent" -ForegroundColor Cyan
    }
    
    # Copy entire directory
    Copy-Item -Path $SourceDir -Destination $backupPath -Recurse -Force
    Write-Host "✅ Backed up: $SourceDir -> $backupPath" -ForegroundColor Green
    
    return $backupPath
}

# Create backups for all critical directories
Write-Host ""
Write-Host "╔════════════════════════════════════════════╗" -ForegroundColor Cyan
Write-Host "║      Creating Source Code Backups         ║" -ForegroundColor Cyan
Write-Host "╚════════════════════════════════════════════╝" -ForegroundColor Cyan
Write-Host ""

$backups = @()
$directories = @(
    "src/blas",
    "src/lapack/computational",
    "src/lapack/auxiliary",
    "include"
)

foreach ($dir in $directories) {
    if (Test-Path $dir) {
        $backup = Create-Backup -SourceDir $dir -BackupParent $BackupDir
        $backups += @{Source = $dir; Backup = $backup}
    }
}

# Create manifest file
$manifest = @{
    CreatedAt = Get-Date -Format "o"
    Backups = $backups
} | ConvertTo-Json -Depth 10

$manifestPath = Join-Path $BackupDir "backup_manifest.json"
Set-Content -Path $manifestPath -Value $manifest -Encoding UTF8

Write-Host ""
Write-Host "╔════════════════════════════════════════════╗"
Write-Host "║         Backup Complete                    ║"
Write-Host "╚════════════════════════════════════════════╝"
Write-Host ""
Write-Host "📦 Total backups created: $($backups.Count)"
Write-Host "📋 Manifest saved to: $manifestPath"
Write-Host ""
Write-Host "To restore a backup, use:"
Write-Host "  Copy-Item -Path (backup_path) -Destination (original_path) -Recurse -Force"
Write-Host ""

