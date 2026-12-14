param([switch]$Rebuild,[switch]$Typeset)
$ErrorActionPreference='Stop'
Push-Location -LiteralPath $PSScriptRoot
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
    Invoke-IsingProofCheck 'certificate.py' 'certificate.log'
    Invoke-IsingProofCheck 'two_bands.py' 'two_bands.log'
    Invoke-IsingProofCheck 'ab_bound.py' 'ab_bound.log'
    Invoke-IsingProofCheck 'check_ab_points.py' 'check_ab_points.log'
    $env:OPENBLAS_NUM_THREADS='4'
    foreach($item in 'weight_b','joint_ritz','joint_budget','transition','ab_sharp','ab_interpolate','q8_cylinder','q8_budget','nonzero_heat','boost_filters','cutoff','ward_pairs','commute','joint_atom','annulus','null_forms','null_hardy','fifth_path','tilt_gap','tilt_upper','ad_window','ad_plane','ad_linear','ad_disks','aa_causal','aa_lower','f3_divide','f3_geometry','ab_geometry','ab_no_pole','aa_divisor','ad4_geometry','ad4_long','ad4_threshold','ad6_geometry','ad6_deriv','five_power','bd_middle','bd_values','bd_geometry','eight_values','eight_geometry','abb_check','abd_check','adc_geometry','adc_values','ab_adc','ad5_hardy','c_direction','add_geometry','add_values','ad6_hardy','phase','ac_short','ac_exact','ac_cone','ac_res','virial_levels','virial_test','virial_upper','virial_lower','acf','aac_fibers','aac_angles','af_seven','af_known','af_cone','ad7_hardy','vir8_levels','vir8_twist','vir8_test','vir8_upper','vir8_lower','by_twist','bb_phase','bb_g','seven_split','bg_angles','dd_eight','adb_fibers','bd_local','bg_dd','bg_global','bg_known','bg_cone','bg_arc','bg_five','bg_more','bg_reverse','bg_ad','bg_six','bg_aab','bg_window','bg_rectangle','bg_strip','bg_anchors','bg8_hardy'){
        Invoke-IsingProofCheck "$item.py" "$item.log"
    }
    foreach($case in 'a','b','c','d'){
        foreach($item in 'by_test','by_upper','by_lower'){
            Invoke-IsingProofCheck "$item.py" "${item}_$case.log" @($case)
        }
    }
    if($Typeset){
        New-Item -ItemType Directory -Path 'tmp/pdfs','output/pdf' -Force | Out-Null
        foreach($paper in "spectrum","third_pole","q8","boost","ward_pairs","channel","commute","annulus","four","aaa","fourth","energy","visible4","two_channels","fifth","tilt","ad_window","ad_plane","ad_disks","ad_edge","aa_causal","aa_scat","aa_poles","f3_strip","f3_geometry","f3_match","aa_fusion","ab_fusion","ab_no_pole","aa_divisor","ad4_region","ad4_remove","ad4_threshold","physical5","physical6","trace3","below3","detector","pairframe","triple","tripleq","colors","bdhigh","five_power","five_graph","bd_region","physical7","dd_region","physical8","abb","abd","adc","ab_adc","visible5","c_direction","add","visible6","ab_global","phase","f3_all","ac_strip","ac_local","ac_global","ac_res","noise","seam","isolated","smooth","multiframe","braid","below4","heavy","virial","virial_count","acf","aac_fibers","aac_angles","af_seven","af_strip","af_global","visible7","seam2","detector5","smooth4","frame4","gram5","below5","vir8","by3","bycount","bb_phase","bb_g","seven_split","bbb_fibers","bg_angles","dd_eight","adb_fibers","bd_local","bg_dd","bg_global","bg_known","bg_cone","bg_arc","bg_five","bg_more","point","bg_reverse","bg_ad","bg_six","bg_aab","bg_window","bg_rectangle","bg_strip","bg_anchors","visible8","eight_masses"){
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
