<#
.SYNOPSIS
Builds the web viewer of genie into target/web. With -Test, it also runs the tests of the viewer
in a browser.

.DESCRIPTION
The script builds the WASM module of crates/genie-web and puts these files in target/web.

genie.wasm is the module. genie.js is the script that loads the module and gives the genie
object. genie-wasm.js holds the module in base64. A page that opens from a file needs it, because
the browser does not let such a page fetch genie.wasm. SHA256SUMS holds the SHA-256 checksums of
the three files.

With -Test, Chrome or Edge opens each page of crates/genie-web/js/test from a file, with no
window. The script then reads the result that each page shows. Set GENIE_BROWSER to use another
browser program.

.EXAMPLE
tools/web.ps1 -Test
#>
param([switch]$Test)
$ErrorActionPreference = 'Stop'

$root = Split-Path $PSScriptRoot -Parent
$out = Join-Path $root 'target/web'
$files = @('genie.wasm', 'genie.js', 'genie-wasm.js')

function Find-Browser {
    $candidates = @(
        $env:GENIE_BROWSER,
        'C:\Program Files\Google\Chrome\Application\chrome.exe',
        'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe',
        '/usr/bin/google-chrome',
        '/usr/bin/chromium',
        '/usr/bin/chromium-browser',
        '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome'
    )
    foreach ($candidate in $candidates) {
        if ($candidate -and (Test-Path $candidate)) {
            return $candidate
        }
    }
    throw 'The tests need Chrome or Edge. Set GENIE_BROWSER to the browser program.'
}

# Opens a test page with no window and gives what <pre id="result"> shows at the end.
function Get-Result([string]$Browser, [string]$Page, [string]$Data) {
    $dom = Join-Path $out 'dom.html'
    $errors = Join-Path $out 'browser.log'
    $arguments = @(
        '--headless=new', '--disable-gpu', '--no-first-run', '--no-default-browser-check',
        "--user-data-dir=$Data", '--virtual-time-budget=10000', '--dump-dom',
        ([Uri]$Page).AbsoluteUri
    )
    $process = Start-Process -FilePath $Browser -ArgumentList $arguments -NoNewWindow -Wait `
        -PassThru -RedirectStandardOutput $dom -RedirectStandardError $errors
    $text = [IO.File]::ReadAllText($dom)
    if ($text -match '<pre id="result">([\s\S]*?)</pre>') {
        return [Net.WebUtility]::HtmlDecode($Matches[1])
    }
    return "FAIL`nnot ok the page shows no result (exit code $($process.ExitCode))"
}

Push-Location $root
try {
    cargo build -p genie-web --target wasm32-unknown-unknown --profile web --locked
    if ($LASTEXITCODE -ne 0) {
        throw 'The WASM module did not build.'
    }
    New-Item -ItemType Directory -Force $out | Out-Null
    Copy-Item (Join-Path $root 'target/wasm32-unknown-unknown/web/genie_web.wasm') (Join-Path $out 'genie.wasm')
    Copy-Item (Join-Path $root 'crates/genie-web/js/genie.js') (Join-Path $out 'genie.js')
    $utf8 = New-Object Text.UTF8Encoding($false)
    $base64 = [Convert]::ToBase64String([IO.File]::ReadAllBytes((Join-Path $out 'genie.wasm')))
    [IO.File]::WriteAllText((Join-Path $out 'genie-wasm.js'), "window.genieWasm = '$base64';`n", $utf8)
    $sums = foreach ($name in $files) {
        $hash = (Get-FileHash -Algorithm SHA256 (Join-Path $out $name)).Hash.ToLowerInvariant()
        "$hash  $name"
    }
    [IO.File]::WriteAllText((Join-Path $out 'SHA256SUMS'), ($sums -join "`n") + "`n", $utf8)
    foreach ($name in $files) {
        '{0,-14} {1,12:N0} bytes' -f $name, (Get-Item (Join-Path $out $name)).Length
    }
    if (-not $Test) {
        return
    }
    $browser = Find-Browser
    $tests = Join-Path $out 'test'
    if (Test-Path $tests) {
        Remove-Item -Recurse -Force $tests
    }
    Copy-Item -Recurse (Join-Path $root 'crates/genie-web/js/test') $tests
    $data = Join-Path $out 'browser-data'
    $failed = 0
    foreach ($page in Get-ChildItem $tests -Filter '*.html' | Sort-Object Name) {
        $result = Get-Result $browser $page.FullName $data
        $lines = $result -split '\r?\n'
        if ($lines[0] -ne 'PASS') {
            $failed += 1
        }
        "$($lines[0]) $($page.Name)"
        $lines | Select-Object -Skip 1 | ForEach-Object { "    $_" }
    }
    if ($failed -gt 0) {
        throw "$failed test pages failed."
    }
    'All test pages passed.'
} finally {
    Pop-Location
}
