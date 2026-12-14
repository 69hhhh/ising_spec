[CmdletBinding()]
param([switch]$SkipWindows)
$ErrorActionPreference = "Stop"
Push-Location -LiteralPath $PSScriptRoot
try {
    $checks = @("bootstrap", "cycles", "cone", "uv_checks", "large_cut", "higher_cut", "pole_check", "mixed_check", "seventh_check", "matrix_check", "tri_check", "extra_count", "ff_check", "ch_check", "aj_check", "amplitudes", "remaining", "split_check", "seam_check", "static_check", "fg_check", "dh_check", "light_j_check", "endpoint_check", "middle_check", "rest_check", "corridor_check", "fh_check", "dj_check", "two_charge_check", "q_four_check", "phase_real_check", "lens_check", "signed_check", "external_check", "one_mass_check", "tie_check")
    if (-not $SkipWindows) { $checks += "windows" }
    foreach ($entry in $checks) {
        $extra = @()
        if ($entry -eq "amplitudes") { $extra = @("--check") }
        python -X utf8 -B "$entry.py" @extra | Tee-Object -FilePath "$entry.log"
        if ($LASTEXITCODE -ne 0) { throw "Python failed for $entry" }
    }
    New-Item -Path tmp/pdfs,output/pdf -ItemType Directory -Force | Out-Null
    foreach ($pass in 1,2) {
        xelatex -halt-on-error -file-line-error -interaction=nonstopmode -output-directory=tmp/pdfs -jobname=scattering main.tex > tmp/pdfs/build.txt
        if ($LASTEXITCODE -ne 0) {
            Get-Content -Tail 32 tmp/pdfs/build.txt
            throw "XeLaTeX failed on pass $pass"
        }
    }
    if (Select-String -Path tmp/pdfs/scattering.log -Quiet -Pattern 'Overfull|undefined references|Missing character|multiply defined') {
        throw "Check tmp/pdfs/scattering.log"
    }
    Copy-Item -LiteralPath tmp/pdfs/scattering.pdf -Destination output/pdf/scattering.pdf -Force
    Select-String -Path tmp/pdfs/scattering.log -Pattern 'Output written'
    if ($SkipWindows) { Write-Output "The windows.py check was skipped." }
} finally {
    Pop-Location
}

