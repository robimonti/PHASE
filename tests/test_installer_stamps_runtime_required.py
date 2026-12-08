from pathlib import Path


def _installer(phase_root: Path) -> str:
    return (phase_root / "installer" / "install-phase.ps1").read_text(encoding="utf-8")


def test_missing_stamps_native_binaries_are_fatal(phase_root):
    source = _installer(phase_root)

    failed_branch = source.index("if ($binOk)")
    end = source.index("# Task 6: GMT", failed_branch)
    block = source[failed_branch:end]

    assert "9 mandatory StaMPS binaries ready" in block
    assert "See the preceding error for the exact failing file or probe" in block
    assert 'throw "StaMPS executables or runtime dependencies could not be prepared.' in block


def test_installer_creates_unified_hub_shortcut(phase_root):
    source = _installer(phase_root)

    apps_start = source.index("$apps = @(")
    apps_end = source.index("foreach ($a in $apps)", apps_start)
    apps = source[apps_start:apps_end]

    assert "@{ Name = 'PHASE'; Launcher = 'PHASE_Hub.m'; Function = 'PHASE_Hub' }" in apps
    assert "@{ Name = 'PHASE StaMPS'" not in apps
    assert "PHASE_Hub; catch ME" in source
    assert "Join-Path $desktop 'PHASE.lnk'" in source
    assert "'PHASE_Hub_UI.html'" in source


def test_installer_clones_main_and_launches_unified_hub(phase_root):
    source = _installer(phase_root)

    assert "[string]$PhaseBranch = 'main'" in source
    assert "$Script:PhaseBranch = $PhaseBranch" in source
    assert "Launcher = 'PHASE_Hub.m'; Function = 'PHASE_Hub'" in source
    assert "$sc.TargetPath = Join-Path $env:SystemRoot 'System32\\WindowsPowerShell\\v1.0\\powershell.exe'" in source
    assert "-File `\"$bootstrap`\"" in source
    assert "Open $($a.Name) in MATLAB App Designer" not in source


def test_installer_stages_git_locally_and_kills_timed_out_process_trees(phase_root):
    source = _installer(phase_root)

    assert "function Invoke-ProcessWithTimeout" in source
    assert "System.Diagnostics.ProcessStartInfo" in source
    assert "$psi.RedirectStandardOutput = $true" in source
    assert "$psi.RedirectStandardError = $true" in source
    assert "$proc.StandardOutput.ReadToEndAsync()" in source
    assert "$proc.WaitForExit($TimeoutSeconds * 1000)" in source
    assert "taskkill.exe /PID $proc.Id /T /F" in source
    assert "$env:GIT_TERMINAL_PROMPT = '0'" in source
    assert '"phase-git-stage-"' in source
    assert "Clone completed locally; copying to $Destination" in source
    assert "robocopy.exe" in source
    assert "if ($copyResult.ExitCode -gt 7)" in source
    assert "Remove-Item -LiteralPath $stagingRoot" in source
    assert "Remove-Item -LiteralPath $Destination -Recurse -Force" in source
    assert "-TimeoutSeconds 600 -Description \"git clone for $Repo\"" in source
    assert "function Get-GitHubBranchArchive" in source
    assert "https://codeload.github.com/$owner/$repository/zip/refs/heads/$escapedBranch" in source
    assert "Git clone failed; downloading the same branch as a GitHub archive" in source
    assert "Write-ProcessDiagnostics -Result $cloneResult" in source


def test_installer_cleans_legacy_runtime_and_keeps_engine_editable(phase_root):
    source = _installer(phase_root)

    assert "function Remove-PhaseLegacyRuntimeFiles" in source
    assert "'legacy'" in source
    assert "'srtm_precache.py', 'snap_dim_version_check.py'" in source
    assert "$_.Name -notin $runtimeTools" in source
    assert "Retained SNAP runtime helpers in tools." in source
    assert "function Set-PhaseEngineHidden" not in source
    assert "Set-PhaseEngineHidden -EngineDir $engineDir" not in source
    assert "function Set-PhaseEngineVisible" in source
    assert "-band (-bnot [System.IO.FileAttributes]::Hidden)" in source
    assert "Set-PhaseEngineVisible -EngineDir $engineDir" in source
    assert "editable MATLAB sources live in the visible folder" in source
    assert "function Assert-PhaseStandaloneRuntime" in source
    assert "Assert-PhaseStandaloneRuntime -PhaseDir $phaseDir" in source
    assert "Nothing was cleaned" in source
    assert "geoSplinter\\windows\\geoSplinter_analysis.exe" in source
    assert "geoSplinter\\windows\\geoSplinter_synthesis.exe" in source


def test_installer_compiler_resolves_defaults_after_parameter_binding(phase_root):
    compiler = (phase_root / "installer" / "compile-to-exe.ps1").read_text(encoding="utf-8")

    param_block = compiler[compiler.index("param(") : compiler.index(")\n\n$ErrorActionPreference")]
    assert "Join-Path $PSScriptRoot" not in param_block
    assert "$scriptPath = $MyInvocation.MyCommand.Path" in compiler
    assert "$Source = Join-Path $scriptDir 'install-phase.ps1'" in compiler
    assert "$Output = Join-Path $scriptDir 'install-phase.exe'" in compiler


def test_production_launchers_open_the_standalone_applications(phase_root):
    prep = (phase_root / "PHASE_Preprocessing.m").read_text(encoding="utf-8")
    stamps = (phase_root / "PHASE_Preprocessing" / "PHASE_StaMPS.m").read_text(encoding="utf-8")
    model = (phase_root / "PHASE_Model.m").read_text(encoding="utf-8")

    assert "app = phase_preprocessing.App(rootDir,projectRoot);" in prep
    assert "app = phase_stamps.App(workDir, launcherDir);" in stamps
    assert "app = phase_model.App(rootDir,projectRoot);" in model
    for retired in ("PHASE_Preprocessing_beta.m", "PHASE_Model_beta.m",
                    "PHASE_Preprocessing/PHASE_StaMPS_beta.m", "+phase_model_beta",
                    "PHASE_Preprocessing/+phase_preprocessing_beta",
                    "PHASE_Preprocessing/+phase_stamps_beta"):
        assert not (phase_root / retired).exists()
    assert not (phase_root / "PHASE_Preprocessing.mlapp").exists()
    assert not (phase_root / "PHASE_model.mlapp").exists()
    assert not (phase_root / "PHASE_Preprocessing" / "PHASE_StaMPS.mlapp").exists()
    notes = (phase_root / "RELEASE_NOTES.md").read_text(encoding="utf-8")
    readme = (phase_root / "README.md").read_text(encoding="utf-8")
    assert "Do not clone the repository" in notes
    assert "GitHub Releases" in readme
    assert "**Code → Download ZIP** as an installer" in readme
    assert not (phase_root / "installer" / "install-phase.exe").exists()
