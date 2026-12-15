$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath $PSScriptRoot
try {
    New-Item -ItemType Directory -Force -Path 'tmp/pdfs','output/pdf' | Out-Null
    $lines = @()
    foreach ($script in @('check.py','fusion.py','chains.py','bounds.py','unitary.py','spectator.py','cutoff.py','events.py','separate.py','shortspin.py')) {
        $lines += "---- $script ----"
        $lines += & python -B $script
        if ($LASTEXITCODE -ne 0) { throw "Verification failed for $script" }
    }
    $lines | Set-Content -LiteralPath 'check.log' -Encoding utf8
    $lines
    foreach ($name in @('eight','only_eight')) {
        foreach ($pass in 1..3) {
            & xelatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs "$name.tex" | Select-Object -Last 4
            if ($LASTEXITCODE -ne 0) { throw "XeLaTeX failed on pass $pass for $name" }
        }
        $bad = Select-String -Path "tmp/pdfs/$name.log" -Pattern 'Overfull|undefined references|Missing character|Rerun to get|multiply defined'
        if ($bad) { $bad; throw 'Review the XeLaTeX log.' }
        Copy-Item -LiteralPath "tmp/pdfs/$name.pdf" -Destination "output/pdf/$name.pdf" -Force
        Get-FileHash -LiteralPath "output/pdf/$name.pdf" -Algorithm SHA256
    }
}
finally {
    Pop-Location
}
