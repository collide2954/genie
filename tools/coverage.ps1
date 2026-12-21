<#
.SYNOPSIS
Fails when the tests run a smaller part of a crate than on 2026-12-19. Run it before each release.

.DESCRIPTION
The script runs all tests with cargo-llvm-cov, which counts the lines that the tests run. Then it
compares the share of each crate with its share on 2026-12-19, the day of the first count. When
new tests raise a share for good, write the new share in this script.

The run takes about 15 minutes and builds in target/llvm-cov-target. It needs cargo-llvm-cov and
the programs llvm-cov and llvm-profdata, which come with the component llvm-tools of a Rust
toolchain. The script looks for them in all toolchains of the computer. Set LLVM_COV and
LLVM_PROFDATA to use other ones.

.PARAMETER Files
The number of files that the list of files with untested lines shows.

.EXAMPLE
tools/coverage.ps1
#>
param([int]$Files = 10)
$ErrorActionPreference = 'Stop'

# The least share of the lines of each crate in percent.
$least = [ordered]@{
    'genie-core'    = 98.8
    'genie-formats' = 95.0
    'genie-render'  = 98.4
    'genie-web'     = 95.5
    'genie'         = 91.6
    'genie-cli'     = 63.2
}
$root = Split-Path $PSScriptRoot -Parent

# Finds the programs of LLVM in the active toolchain or in another one.
function Find-Tools {
    if ($env:LLVM_COV -and $env:LLVM_PROFDATA) {
        return
    }
    $active = rustc --print sysroot
    $others = Get-ChildItem (Split-Path $active -Parent) -Directory | ForEach-Object { $_.FullName }
    foreach ($toolchain in @($active) + @($others)) {
        $programs = Get-ChildItem (Join-Path $toolchain 'lib/rustlib/*/bin/llvm-*') -File
        $cov = $programs | Where-Object { $_.BaseName -eq 'llvm-cov' } | Select-Object -First 1
        $profdata = $programs | Where-Object { $_.BaseName -eq 'llvm-profdata' } |
            Select-Object -First 1
        if ($cov -and $profdata) {
            $env:LLVM_COV = $cov.FullName
            $env:LLVM_PROFDATA = $profdata.FullName
            return
        }
    }
    throw 'The LLVM programs are missing. Run "rustup component add llvm-tools".'
}

Push-Location $root
try {
    Find-Tools
    $report = Join-Path $root 'target/coverage.json'
    cargo llvm-cov --workspace --locked --no-fail-fast --json --summary-only --output-path $report
    if ($LASTEXITCODE -ne 0) {
        throw 'The tests failed.'
    }
    $lines = foreach ($file in (Get-Content -Raw $report | ConvertFrom-Json).data[0].files) {
        if ($file.filename -match 'crates[\\/]([\w-]+)[\\/](.+)$') {
            [PSCustomObject]@{
                Crate   = $Matches[1]
                Name    = $Matches[2].Replace('\', '/')
                Count   = $file.summary.lines.count
                Covered = $file.summary.lines.covered
            }
        }
    }
    $low = 0
    foreach ($crate in $least.Keys) {
        $own = $lines | Where-Object { $_.Crate -eq $crate }
        $count = ($own | Measure-Object Count -Sum).Sum
        $share = [Math]::Round(100 * ($own | Measure-Object Covered -Sum).Sum / $count, 1)
        $word = 'ok'
        if ($share -lt $least[$crate]) {
            $word = 'LOW'
            $low += 1
        }
        '{0,-4} {1,-14} {2,5:N1} % of {3,6} lines, at least {4:N1} %' -f $word, $crate, $share,
            $count, $least[$crate]
    }
    'Files with the most lines that no test runs:'
    $lines | Sort-Object { $_.Covered - $_.Count } | Select-Object -First $Files | ForEach-Object {
        '  {0,5} of {1,5} lines, {2}/{3}' -f ($_.Count - $_.Covered), $_.Count, $_.Crate, $_.Name
    }
    if ($low -gt 0) {
        throw "The tests cover too little of $low crates."
    }
} finally {
    Pop-Location
}
