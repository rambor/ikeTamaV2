# Paired assessment of ikeTama on BSA and dsDNA at once: every (dataset, seed) runs as its own process, in parallel.
# Usage (PowerShell):  tests\assess.ps1 -Out <folder> [-Seeds 1,2,3,4,5,6] [-Extra '--gmdPartners 0'] [-Mode gasMD|single]
#   gasMD  : ikeTama --gasMD (the hybrid)
#   single : the SinglePhase lattice model (no --gasMD), the baseline
# Writes <Out>\summary.csv: dataset, seed, score, empty bins, clusters, atoms, Rg (model / data), the principal-axis
# ratios L1/L3 and L2/L3 of the model (a straight 25 bp rod: L1/L3 >> 1), and the run time.
param(
    [Parameter(Mandatory=$true)][string]$Out,
    [int[]]$Seeds = @(1, 2, 3, 4, 5, 6),
    [string]$Extra = '',
    [ValidateSet('gasMD', 'single')][string]$Mode = 'gasMD',
    [int]$Parallel = 12,
    [switch]$SummaryOnly          # only summarise the runs already in <Out>
)
$repo = Split-Path -Parent $PSScriptRoot
$exe  = Join-Path $repo 'build\ikeTama.exe'
$data = @{ BSA = Join-Path $repo 'tests\fixtures\BSA_b_v2_pr.dat'; DNA = Join-Path $repo 'tests\fixtures\DNA_25bp_v1_pr.dat' }
$clion = Get-ChildItem 'C:\Program Files\JetBrains' -Directory -Filter 'CLion*' | Sort-Object Name | Select-Object -Last 1
if ($clion) { $env:PATH = "$($clion.FullName)\bin\mingw\bin;$env:PATH" }
New-Item -ItemType Directory -Force $Out | Out-Null
$cpus = (Get-CimInstance Win32_Processor | Measure-Object -Property NumberOfLogicalProcessors -Sum).Sum
$env:OMP_NUM_THREADS = [string][math]::Max(1, [math]::Floor($cpus / $Parallel))   # share the cores between the runs
$Out = (Resolve-Path $Out).Path

$jobs = @()
foreach ($set in 'BSA', 'DNA') {
    foreach ($seed in $Seeds) {
        $dir = Join-Path $Out "$set`_s$seed"
        New-Item -ItemType Directory -Force $dir | Out-Null
        $argList = @($data[$set], '--rngSeed', "$seed") + $(if ($Mode -eq 'gasMD') { @('--gasMD') } else { @() }) + $(if ($Extra) { $Extra -split '\s+' } else { @() })
        if ($SummaryOnly) { $jobs += [pscustomobject]@{ Set = $set; Seed = $seed; Dir = $dir; Start = $null; P = $null }; continue }
        while (@(Get-Process -Name ikeTama -ErrorAction SilentlyContinue).Count -ge $Parallel) { Start-Sleep -Milliseconds 500 }
        $jobs += [pscustomobject]@{ Set = $set; Seed = $seed; Dir = $dir; Start = Get-Date;
            P = Start-Process -FilePath $exe -ArgumentList $argList -WorkingDirectory $dir -NoNewWindow -PassThru `
                  -RedirectStandardOutput (Join-Path $dir 'run.log') -RedirectStandardError (Join-Path $dir 'err.log') }
    }
}
$jobs | Where-Object { $_.P } | ForEach-Object { $_.P.WaitForExit() }

function Get-Shape($pdb) {   # principal axes of the model's atoms: eigenvalues of the gyration tensor (Jacobi rotations)
    $xyz = @(Get-Content $pdb | Where-Object { $_ -match '^ATOM' } | ForEach-Object { ,@([double]$_.Substring(30,8), [double]$_.Substring(38,8), [double]$_.Substring(46,8)) })
    $n = $xyz.Count; if ($n -lt 4) { return $null }
    $c = @(0.0, 0.0, 0.0); foreach ($p in $xyz) { for ($i = 0; $i -lt 3; $i++) { $c[$i] += $p[$i] / $n } }
    $m = New-Object 'double[]' 9                     # m[3 i + j]
    foreach ($p in $xyz) { for ($i = 0; $i -lt 3; $i++) { for ($j = 0; $j -lt 3; $j++) { $m[3*$i+$j] += ($p[$i]-$c[$i])*($p[$j]-$c[$j])/$n } } }
    for ($sweep = 0; $sweep -lt 30; $sweep++) {
        foreach ($pair in @(@(0,1), @(0,2), @(1,2))) {
            $a1 = $pair[0]; $b1 = $pair[1]
            $off = $m[3*$a1+$b1]; if ([math]::Abs($off) -lt 1e-12) { continue }
            $th = 0.5*[math]::Atan2(2*$off, $m[3*$b1+$b1] - $m[3*$a1+$a1]); $cs = [math]::Cos($th); $sn = [math]::Sin($th)
            $r = New-Object 'double[]' 9; $r[0] = 1; $r[4] = 1; $r[8] = 1
            $r[3*$a1+$a1] = $cs; $r[3*$b1+$b1] = $cs; $r[3*$a1+$b1] = $sn; $r[3*$b1+$a1] = -$sn
            $t2 = New-Object 'double[]' 9
            for ($i = 0; $i -lt 3; $i++) { for ($j = 0; $j -lt 3; $j++) { $s = 0.0
                for ($k = 0; $k -lt 3; $k++) { for ($l = 0; $l -lt 3; $l++) { $s += $r[3*$k+$i]*$m[3*$k+$l]*$r[3*$l+$j] } }
                $t2[3*$i+$j] = $s } }
            $m = $t2
        }
    }
    $e = @($m[0], $m[4], $m[8]) | Sort-Object -Descending | ForEach-Object { [math]::Sqrt([math]::Max($_, 1e-9)) }
    [pscustomobject]@{ L1L3 = $e[0]/$e[2]; L2L3 = $e[1]/$e[2]; Rg = [math]::Sqrt($m[0] + $m[4] + $m[8]) }
}
$rows = foreach ($j in $jobs) {
    $log = Join-Path $j.Dir 'run.log'
    $pdb = if ($Mode -eq 'gasMD') { Get-ChildItem $j.Dir -Filter '*_gmd_1.pdb' | Select-Object -First 1 } else { Get-Item (Join-Path $j.Dir 'run.pdb') -ErrorAction SilentlyContinue }
    $row = [ordered]@{ dataset = $j.Set; seed = $j.Seed; score = ''; emptyBins = ''; clusters = ''; atoms = ''; rg = ''; dataRg = ''; L1L3 = ''; L2L3 = ''; seconds = '' }
    $tm = Select-String -Path $log -Pattern '\s(\d+) s\s*$' | Select-Object -Last 1   # GasMD's own run time
    if ($tm) { $row.seconds = $tm.Matches[0].Groups[1].Value }
    if ($Mode -eq 'gasMD') {
        $g = Select-String -Path $log -Pattern 'GAS MD MODEL\s+atoms (\d+) of (\d+) \(clusters (\d+)\)\s+score (\S+)\s+empty bins (\d+)\s+Rg (\S+) \(data (\S+)\)' | Select-Object -Last 1
        if ($g) { $v = $g.Matches[0].Groups; $row.atoms = $v[1].Value; $row.clusters = $v[3].Value; $row.score = $v[4].Value; $row.emptyBins = $v[5].Value; $row.rg = $v[6].Value; $row.dataRg = $v[7].Value }
    } elseif ($pdb) {
        $row.atoms = @(Get-Content $pdb.FullName | Where-Object { $_ -match '^ATOM' }).Count
        $fin = Select-String -Path $log -Pattern '^\s+FINAL =>\s+(\S+)\s+\S+' | Select-Object -Last 1
        if ($fin) { $row.score = $fin.Matches[0].Groups[1].Value; $row.emptyBins = if ([double]$row.score -ge 1.0) { '>=1' } else { '0' } }
        $row.dataRg = @{ BSA = '28.05'; DNA = '26.15' }[$j.Set]   # REAL Rg of the fixtures
    }
    if ($pdb) { $s = Get-Shape $pdb.FullName; if ($s) { $row.L1L3 = '{0:N2}' -f $s.L1L3; $row.L2L3 = '{0:N2}' -f $s.L2L3; if (-not $row.rg) { $row.rg = '{0:N2}' -f $s.Rg } } }
    [pscustomobject]$row
}
$rows | Export-Csv -NoTypeInformation (Join-Path $Out 'summary.csv')
$rows | Format-Table -AutoSize | Out-String -Width 200
