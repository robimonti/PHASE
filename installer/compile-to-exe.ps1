# Compile install-phase.ps1 into install-phase.exe with PS2EXE.
#
# Install PS2EXE once:
#   Install-Module -Name ps2exe -Scope CurrentUser -Force
#
# Then run:
#   powershell -ExecutionPolicy Bypass -File compile-to-exe.ps1
#
# Output: install-phase.exe next to this script.
#
# The executable is distributed separately from the SNAP installer (~500 MB).
# To distribute both in one package:
#   1. Compile the executable with this script.
#   2. Create a ZIP containing:
#        install-phase.exe
#        installers\esa-snap_sentinel_windows-13.0.0.exe   (copy from F:\phase\installers\)
#   3. Extract the ZIP and open install-phase.exe.
#      The script looks for the SNAP installer in the adjacent .\installers\ folder.

[CmdletBinding()]
param(
    [string]$Source,
    [string]$Output,
    [string]$IconFile,
    [string]$DefaultPhaseBranch,
    [switch]$Force
)

$ErrorActionPreference = 'Stop'

# Windows PowerShell can evaluate parameter default expressions before
# $PSScriptRoot has been populated. Resolve defaults only after param() so the
# script works consistently from -File, relative paths and older PS5 hosts.
$scriptPath = $MyInvocation.MyCommand.Path
$scriptDir = if (-not [string]::IsNullOrWhiteSpace($PSScriptRoot)) {
    $PSScriptRoot
} elseif (-not [string]::IsNullOrWhiteSpace($scriptPath)) {
    Split-Path -Parent $scriptPath
} else {
    (Get-Location).Path
}
if ([string]::IsNullOrWhiteSpace($Source)) {
    $Source = Join-Path $scriptDir 'install-phase.ps1'
}
if ([string]::IsNullOrWhiteSpace($Output)) {
    $Output = Join-Path $scriptDir 'install-phase.exe'
}
if ([string]::IsNullOrWhiteSpace($IconFile)) {
    $IconFile = Join-Path $scriptDir 'PHASE.ico'
}

if (-not (Test-Path $Source)) {
    throw "Source file not found: $Source"
}

if (-not (Get-Module -ListAvailable -Name ps2exe)) {
    Write-Host "Installing the PS2EXE module for the current user..."
    Install-Module -Name ps2exe -Scope CurrentUser -Force -AllowClobber
}

Import-Module ps2exe

if ((Test-Path $Output) -and -not $Force) {
    $ans = Read-Host "$Output already exists. Overwrite? (y/N)"
    if ($ans -notin @('s','S','y','Y')) {
        Write-Host "Build canceled."
        exit 0
    }
}

Write-Host "Compiling $Source -> $Output ..." -ForegroundColor Cyan

$ps2exeArgs = @{
    inputFile  = $Source
    outputFile = $Output
    title      = 'PHASE Installer'
    description = 'PHASE 7 unified hub installer'
    company    = 'Roberto Monti and pyccino'
    product    = 'PHASE'
    version    = '7.6.3.0'
    noConsole  = $true
    requireAdmin = $false
    STA        = $true
}
if ($DefaultPhaseBranch -match '^v(7\.\d+\.\d+)$') {
    $ps2exeArgs.version = "$($Matches[1]).0"
}
if ($IconFile -and (Test-Path $IconFile)) {
    $ps2exeArgs.iconFile = $IconFile
}

$temporarySource = $null
try {
    $scriptText = Get-Content -LiteralPath $Source -Raw
    if (-not [string]::IsNullOrWhiteSpace($DefaultPhaseBranch)) {
        if ($DefaultPhaseBranch -notmatch '^[A-Za-z0-9_./-]+$') {
            throw "Branch name is not safe for embedding: $DefaultPhaseBranch"
        }
        $marker = "[string]`$PhaseBranch = 'main'"
        if (-not $scriptText.Contains($marker)) {
            throw "Expected default branch declaration not found in $Source"
        }
        $scriptText = $scriptText.Replace($marker, "[string]`$PhaseBranch = '$DefaultPhaseBranch'")
        if ($DefaultPhaseBranch -match '^v7\.\d+\.\d+$') {
            $scriptText = $scriptText.Replace('v7.6.3 preview', $DefaultPhaseBranch)
        }
        Write-Host "Embedded PHASE branch: $DefaultPhaseBranch"
    }
    $logoPath = Join-Path $scriptDir 'installer-logo.png'
    if (-not (Test-Path -LiteralPath $logoPath)) {
        throw "Installer logo not found: $logoPath"
    }
    $logoMarker = "`$Script:EmbeddedLogoBase64 = ''"
    if (-not $scriptText.Contains($logoMarker)) {
        throw "Expected embedded logo marker not found in $Source"
    }
    $logoBase64 = [Convert]::ToBase64String([IO.File]::ReadAllBytes($logoPath))
    $scriptText = $scriptText.Replace($logoMarker, "`$Script:EmbeddedLogoBase64 = '$logoBase64'")
    $temporarySource = Join-Path $env:TEMP ("phase-installer-" + [guid]::NewGuid().ToString('N') + '.ps1')
    Set-Content -LiteralPath $temporarySource -Value $scriptText -Encoding UTF8
    $ps2exeArgs.inputFile = $temporarySource
    Invoke-PS2EXE @ps2exeArgs
} finally {
    if ($temporarySource -and (Test-Path -LiteralPath $temporarySource)) {
        Remove-Item -LiteralPath $temporarySource -Force
    }
}

if (Test-Path $Output) {
    $size = (Get-Item $Output).Length / 1MB
    Write-Host "✓ Built: $Output ($([math]::Round($size, 2)) MB)" -ForegroundColor Green
    Write-Host ""
    Write-Host "To distribute a complete package with SNAP:"
    Write-Host "  1. mkdir phase-installer-package"
    Write-Host "  2. copy install-phase.exe phase-installer-package\"
    Write-Host "  3. mkdir phase-installer-package\installers"
    Write-Host "  4. copy F:\phase\installers\esa-snap_sentinel_windows-13.0.0.exe phase-installer-package\installers\"
    Write-Host "  5. Compress-Archive phase-installer-package phase-installer-v7.zip"
} else {
    throw "Build failed: $Output was not created."
}
