param([switch]$PdfOnly)
$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath $PSScriptRoot
try {
    New-Item -ItemType Directory -Force -Path 'tmp/pdfs', 'output/pdf' | Out-Null
    if (-not $PdfOnly) {
        foreach ($scriptName in 'verify_ff','mixed_check','pole_check_ff','jet_check_ff','route_check_ff','diagonal_check_ff','finite_table_ff','eight_norm_ff','short_filter_ff','low_current_ff','higher_kernel_ff','shell_weight_ff','projection_ff','residue_ff','level_two_ff') {
            $lines = & python -B "$scriptName.py"
            if ($LASTEXITCODE -ne 0) { throw "Check failed in $scriptName" }
            $lines | Set-Content -Encoding utf8 -LiteralPath "$scriptName.log"
            $lines | Select-Object -Last 1
        }
    }
    foreach ($document in 'critical_kernels','form_factor') {
        foreach ($pass in 1,2,3) {
            & xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs "$document.tex" > "tmp/pdfs/$document-build$pass.txt"
            if ($LASTEXITCODE -ne 0) { throw "XeLaTeX pass $pass failed in $document" }
        }
        $warnings = Select-String -Path "tmp/pdfs/$document.log" -Pattern 'Overfull|Missing character|LaTeX Warning:|Package hyperref Warning|^!'
        if ($warnings) { throw ($warnings -join [Environment]::NewLine) }
        Copy-Item -LiteralPath "tmp/pdfs/$document.pdf" -Destination "output/pdf/$document.pdf" -Force
        Write-Output "Compiled output/pdf/$document.pdf"
    }
} finally {
    Pop-Location
}
