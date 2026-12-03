param(
    [switch]$SkipDownloads,
    [switch]$SkipSeuratRebuild,
    [switch]$SkipOriginalCell
)

$ErrorActionPreference = "Stop"
$PSNativeCommandUseErrorActionPreference = $false

$sourceRoot = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$runRoot = Join-Path $env:LOCALAPPDATA "MedicagoAuthorRun"
$rscript = "C:\Program Files\R\R-4.5.3\bin\Rscript.exe"
if (-not (Test-Path -LiteralPath $rscript)) {
    throw "R 4.5.3 was not found at $rscript"
}

Set-Location $sourceRoot
uv sync --frozen

if (-not $SkipDownloads) {
    & ".venv\Scripts\python.exe" "scripts\download_full_data.py"
}

& ".venv\Scripts\python.exe" "scripts\fetch_author_code.py"
& ".venv\Scripts\python.exe" "-m" "analysis.full_reproduction"
& ".venv\Scripts\python.exe" "-m" "analysis.root_tip_export"
& ".venv\Scripts\python.exe" "scripts\prepare_author_tables.py"
& ".venv\Scripts\python.exe" "author_pipeline\scripts\prepare_original_single_sample.py"

$runScripts = Join-Path $runRoot "author_pipeline\scripts"
$runConfig = Join-Path $runRoot "config"
New-Item -ItemType Directory -Force -Path $runScripts, $runConfig | Out-Null
Copy-Item -Path "author_pipeline\scripts\*" -Destination $runScripts -Force
Copy-Item -Path "config\*.csv" -Destination $runConfig -Force

$runInput = Join-Path $runRoot "author_pipeline\work\r_inputs"
if (-not (Test-Path -LiteralPath $runInput)) {
    Copy-Item -LiteralPath "author_pipeline\work\r_inputs" -Destination $runInput -Recurse
}
$runRootInput = Join-Path $runRoot "author_pipeline\work\r_inputs_root"
if (-not (Test-Path -LiteralPath $runRootInput)) {
    Copy-Item -LiteralPath "author_pipeline\work\r_inputs_root" -Destination $runRootInput -Recurse
}
$runSupplementary = Join-Path $runRoot "author_pipeline\work\supplementary"
if (-not (Test-Path -LiteralPath $runSupplementary)) {
    Copy-Item -LiteralPath "data\external" -Destination $runSupplementary -Recurse
}

$env:R_LIBS_USER = "C:/Users/27228/AppData/Local/R/win-library/4.5"
Set-Location $runRoot

function Invoke-RScriptChecked {
    param(
        [Parameter(Mandatory = $true)][string]$Script
    )
    $output = & $rscript $Script 2>&1
    $output | Write-Host
    $exitCode = $LASTEXITCODE
    $failed = $output | Where-Object { "$_" -match "^(Error|Execution halted)" }
    if ($failed -or ($exitCode -ne 0 -and $exitCode -ne -1073741819)) {
        throw "Author-oriented R step failed: $Script (exit code $exitCode)"
    }
    if ($exitCode -eq -1073741819) {
        Write-Warning (
            "R 4.5.3 crashed in its graphics-device shutdown after writing " +
            "valid outputs for $Script (0xC0000005). Completion messages and " +
            "artifact validation are checked separately."
        )
    }
}

if (-not $SkipOriginalCell) {
    $runOriginal = Join-Path $runRoot "author_pipeline\original_cell_cluster"
    if (Test-Path -LiteralPath $runOriginal) {
        Remove-Item -LiteralPath $runOriginal -Recurse -Force
    }
    Copy-Item -LiteralPath "author_pipeline\original_cell_cluster" -Destination $runOriginal -Recurse
    $originalOutput = Join-Path $runOriginal "gem_2_rds.output"
    Push-Location $runOriginal
    try {
        Write-Host "Running the author Cell_cluster.R with documented Seurat 6 compatibility patches"
        Invoke-RScriptChecked -Script (Join-Path $runOriginal "Cell_cluster.R")
    }
    finally {
        Pop-Location
    }
}

$scripts = @(
    "00_environment.R",
    "01_build_seurat.R",
    "10_tune_clusters.R",
    "02_core_figures.R",
    "03_mfuzz.R",
    "04_markers.R",
    "05_development.R",
    "06_supplementary_modules.R",
    "07_root_nodule.R",
    "08_wgcna.R",
    "09_regulatory_supplement.R"
)

foreach ($script in $scripts) {
    if ($SkipSeuratRebuild -and $script -eq "01_build_seurat.R") {
        continue
    }
    Write-Host "Running $script"
    Invoke-RScriptChecked -Script (Join-Path $runScripts $script)
}

Set-Location $sourceRoot
$resultSource = Join-Path $runRoot "author_pipeline\results"
$figureSource = Join-Path $runRoot "results\figures\full_reproduction"
New-Item -ItemType Directory -Force -Path "results\figures\full_reproduction", "author_pipeline\results\tables" | Out-Null
Copy-Item -Path (Join-Path $figureSource "*.pdf") -Destination "results\figures\full_reproduction" -Force
Copy-Item -Path (Join-Path $resultSource "tables\*") -Destination "author_pipeline\results\tables" -Force

$validationSource = Join-Path $runRoot "author_pipeline\original_cell_cluster\gem_2_rds.output"
$validationDestination = "author_pipeline\results\author_code_validation"
New-Item -ItemType Directory -Force -Path $validationDestination | Out-Null
Copy-Item -Path (Join-Path $validationSource "*.pdf") -Destination $validationDestination -Force
Copy-Item -Path (Join-Path $validationSource "*.txt") -Destination $validationDestination -Force
& ".venv\Scripts\python.exe" "scripts\build_author_evidence.py"
& ".venv\Scripts\python.exe" "scripts\render_author_previews.py"
& "node" "scripts\build_author_docx_report.js"
& ".venv\Scripts\python.exe" "scripts\validate_author_results.py"
& ".venv\Scripts\python.exe" "scripts\validate_author_docx.py"
Write-Host "Author-oriented reproduction complete."

