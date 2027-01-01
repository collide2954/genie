<#
.SYNOPSIS
Fails when the tests do not see a fault in the changed lines of genie-core and genie-formats.

.DESCRIPTION
cargo-mutants puts one fault after the other into a copy of the code, for example a + in place of
a -, and runs the tests of the crate each time. A fault that no test sees shows where a test is
missing. The script makes faults only in the lines that differ from the last commit. One fault
takes about 15 seconds in genie-core and about 30 seconds in genie-formats.

The workflow Quality runs this script for each branch check/NAME, on up to 16 machines at the
same time.

A fault that makes a test run too long counts as seen, because a loop without an end is easy to
see. For faults that change no result, .cargo/mutants.toml has the list exclude_re.

When the tests see all faults, the script writes the checksum of the changes to
target/mutants/passed.txt. A second run with the same changes then ends at once.

.PARAMETER Base
The commit to compare with. HEAD takes the changes that are not in a commit yet.

.PARAMETER Continue
Leaves out the faults that the tests saw in the last run, for example after a new test or after a
stop.

.PARAMETER All
Takes all lines of genie-core, as before a release. This takes about 12 hours on one computer.

.PARAMETER Jobs
The number of faults that the script tests at the same time. Each job builds in a folder of its
own.

.PARAMETER Plan
Counts the faults and runs no test. The script then gives the parts of the faults as a list in
JSON, with about 25 faults in each part. The matrix of a workflow reads this list.

.PARAMETER Shard
Takes one part of the faults, for example 2/8 for the third of eight parts. The faults then go
into the files of this folder in place of a copy, so use it only on a machine of a workflow.

.EXAMPLE
tools/mutants.ps1

.EXAMPLE
tools/mutants.ps1 -Base main -Jobs 2
#>
param(
    [string]$Base = 'HEAD',
    [switch]$Continue,
    [switch]$All,
    [int]$Jobs = 1,
    [switch]$Plan,
    [string]$Shard
)
$ErrorActionPreference = 'Stop'

$crates = @('genie-core', 'genie-formats')
$root = Split-Path $PSScriptRoot -Parent
$out = Join-Path $root 'target/mutants'

# Writes the changes of the two crates since the base to a file. New files count too. An index of
# its own keeps the index of the repository as it is.
function Write-Changes([string]$File) {
    $paths = $crates | ForEach-Object { ":(glob)crates/$_/**/*.rs" }
    $env:GIT_INDEX_FILE = Join-Path $out 'index'
    try {
        git read-tree $Base
        if ($LASTEXITCODE -ne 0) {
            throw "git cannot read the commit $Base."
        }
        git add --all -- $paths
        git diff --cached --no-color --no-ext-diff "--output=$File" $Base -- $paths
        if ($LASTEXITCODE -ne 0) {
            throw 'git cannot give the changes.'
        }
    } finally {
        Remove-Item Env:GIT_INDEX_FILE
    }
}

# Gives the parts of the faults in JSON, for example ["0/2","1/2"].
function Get-Parts([string[]]$Faults) {
    $lines = @(cargo mutants --list @Faults)
    if ($LASTEXITCODE -ne 0) {
        throw 'cargo mutants cannot list the faults.'
    }
    $count = [int][Math]::Min(16, [Math]::Ceiling($lines.Count / 25))
    Write-Host "$($lines.Count) faults in $count parts"
    $parts = @(for ($part = 0; $part -lt $count; $part++) { "$part/$count" })
    ConvertTo-Json -Compress -InputObject $parts
}

Push-Location $root
try {
    New-Item -ItemType Directory -Force $out | Out-Null
    if ($All) {
        $faults = @('--package', 'genie-core')
    } else {
        $changes = Join-Path $out 'changes.diff'
        Write-Changes $changes
        if ((Get-Item $changes).Length -eq 0) {
            Write-Host 'No code of genie-core or genie-formats changed.'
            if ($Plan) {
                '[]'
            }
            return
        }
        $faults = @('--in-diff', $changes)
        $crates | ForEach-Object { $faults += @('--package', $_) }
    }
    if ($Plan) {
        Get-Parts $faults
        return
    }
    $passed = Join-Path $out 'passed.txt'
    if (-not $All) {
        $sum = (Get-FileHash -Algorithm SHA256 $changes).Hash
        if ((Test-Path $passed) -and (Get-Content $passed) -contains $sum) {
            'The tests saw all faults in these changes in an earlier run.'
            return
        }
    }
    $results = Join-Path $out 'mutants.out'
    $options = @('--output', $out, '--no-shuffle', '--cargo-arg=--locked')
    if ($All) {
        # All tests of genie-core are unit tests, so each fault needs only one build of the crate.
        # Without debug data, this build takes less time.
        $options += '--cargo-arg=--lib'
        $env:CARGO_PROFILE_TEST_DEBUG = '0'
    }
    if ($Shard) {
        $options += @('--shard', $Shard, '--sharding', 'round-robin', '--in-place')
    } else {
        $options += @('--jobs', $Jobs)
    }
    if ($Continue) {
        $options += '--iterate'
    } elseif (Test-Path $results) {
        Remove-Item -Recurse -Force $results
    }
    # A fault can make a loop that fills the memory until the computer stops. With a limit for each
    # program, only its test stops, and the fault counts as seen. Windows has no such limit.
    if (Get-Command prlimit -ErrorAction Ignore) {
        prlimit "--as=$(8GB)" cargo mutants @options @faults
    } else {
        cargo mutants @options @faults
    }
    $code = $LASTEXITCODE
    if ($code -notin 0, 2, 3) {
        throw "cargo mutants stopped with exit code $code."
    }
    # With a test that ran too long, the exit code is 3, also when the tests did not see other
    # faults. So the list of these faults decides.
    $missed = @()
    if ($code -ne 0) {
        Get-Content (Join-Path $results 'timeout.txt') | Where-Object { $_ } |
            ForEach-Object { "TOO LONG $_" }
        $missed = @(Get-Content (Join-Path $results 'missed.txt') | Where-Object { $_ })
    }
    if ($missed.Count -gt 0) {
        $missed | ForEach-Object { "NOT SEEN $_" }
        throw "The tests do not see $($missed.Count) faults."
    }
    if (-not $All -and -not $Shard) {
        [IO.File]::WriteAllText($passed, "$sum`n")
    }
    'The tests see all faults.'
} finally {
    Pop-Location
}
# The exit code of cargo mutants is not 0 after a test that ran too long, which counts as seen.
exit 0
