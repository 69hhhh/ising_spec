param([switch]$Rebuild,[switch]$Typeset)
$ErrorActionPreference='Stop'
Push-Location -LiteralPath (Join-Path $PSScriptRoot ../..)
$oldPath=$env:PYTHONPATH
$oldBLAS=$env:OPENBLAS_NUM_THREADS
try {
    $ref=(Resolve-Path -LiteralPath '../ising_spec1').Path
    $env:PYTHONPATH="$ref;$ref\_deps;$oldPath"
    function Invoke-IsingProofCheck {
        param([string]$Script,[string]$Log,[string[]]$Options)
        python -X utf8 -B $Script @Options | Tee-Object -FilePath $Log
        if($LASTEXITCODE -ne 0){throw "Calculation failed in $Script"}
    }
    if($Rebuild){
        Invoke-IsingProofCheck 'make_words.py' 'words.log' @('40')
        Invoke-IsingProofCheck 'audit_spin.py' 'audit40.log' @('40')
        Invoke-IsingProofCheck 'mass_matrix.py' 'mass32.log' @('32')
        Invoke-IsingProofCheck 'mass_matrix.py' 'mass40.log' @('40')
        Invoke-IsingProofCheck 'seventh.py' 'seventh.log'
    }
    foreach($item in 'q8_budget','nonzero_heat','boost_filters','cutoff','ward_pairs','commute','joint_atom','annulus','null_forms','null_hardy','fifth_path','tilt_gap','tilt_upper','ad_window','ad_plane','ad_linear','ad_disks','aa_causal','aa_lower'){
        Invoke-IsingProofCheck "$item.py" "$item.log"
    }
    if($Typeset){
        New-Item -ItemType Directory -Path 'tmp/pdfs','output/pdf' -Force | Out-Null
        foreach($paper in "spectrum","third_pole","q8","boost","ward_pairs","channel","commute","annulus","four","aaa","fourth","energy","visible4","two_channels","fifth","tilt","ad_window","ad_plane","ad_disks","ad_edge","aa_causal","aa_scat","aa_poles"){
        foreach($i in 1..2){
            xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs "$paper.tex" | Select-Object -Last 4
            if($LASTEXITCODE -ne 0){throw 'XeLaTeX failed'}
        }
        if(Select-String -Path "tmp/pdfs/$paper.log" -Pattern 'Overfull|undefined references|Missing character' -Quiet){throw 'Check layout or references'}
        Copy-Item -LiteralPath "tmp/pdfs/$paper.pdf" -Destination "output/pdf/$paper.pdf"
        }
    }
} finally {
    $env:PYTHONPATH=$oldPath
    $env:OPENBLAS_NUM_THREADS=$oldBLAS
    Pop-Location
}












