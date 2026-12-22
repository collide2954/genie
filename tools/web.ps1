<#
.SYNOPSIS
Builds the web viewer of genie into target/web. With -Test, it also runs the tests of the viewer
in a browser.

.DESCRIPTION
The script builds the WASM module of crates/genie-web and puts these files in target/web.

genie.wasm is the module. genie.js is the script that loads the module and gives the genie
object. genie-wasm.js holds the module in base64. A page that opens from a file needs it, because
the browser does not let such a page fetch genie.wasm. genie-quarto.js opens the viewers that the
Quarto extension puts in a page. genie-quarto-VERSION.zip is the Quarto extension, with these
scripts and the licenses. target/web/quarto has the extension and its example document.
SHA256SUMS holds the SHA-256 checksums of the files. The script fails when a file is larger than
its limit.

With -Test, Chrome or Edge opens each page of crates/genie-web/js/test from a file, with no
window. The script asks the browser for the result of the page through the DevTools protocol on
127.0.0.1 until the page shows PASS or FAIL. Set GENIE_BROWSER to use another browser program.
A test page whose body has the attribute data-picture leaves a PNG picture of itself in
target/web/pictures. The tests do not see the look of the viewer, so a person looks at them.

.EXAMPLE
tools/web.ps1 -Test
#>
param([switch]$Test)
$ErrorActionPreference = 'Stop'

$root = Split-Path $PSScriptRoot -Parent
$out = Join-Path $root 'target/web'
$files = @('genie.wasm', 'genie.js', 'genie-wasm.js', 'genie-quarto.js')
# The most bytes of each file. A page with a viewer loads these files, so they must not grow
# without a reason. The limits are about a tenth over the sizes of 2026-12-22. A change that needs
# more bytes also raises the limit here.
$limits = @{
    'genie.wasm'       = 1940000
    'genie.js'         = 66000
    'genie-wasm.js'    = 2590000
    'genie-quarto.js'  = 5700
    'genie-quarto.zip' = 1380000
}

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

# Sends one command over the DevTools protocol to a page or to the browser, and gives the answer.
function Send-DevTools([string]$Address, [string]$Method, [hashtable]$Arguments) {
    $socket = New-Object Net.WebSockets.ClientWebSocket
    $none = [Threading.CancellationToken]::None
    try {
        $socket.ConnectAsync([Uri]$Address, $none).Wait()
        $command = @{ id = 1; method = $Method; params = $Arguments } |
            ConvertTo-Json -Compress -Depth 5
        $bytes = [ArraySegment[byte]]::new([Text.Encoding]::UTF8.GetBytes($command))
        $socket.SendAsync($bytes, [Net.WebSockets.WebSocketMessageType]::Text, $true, $none).Wait()
        $buffer = New-Object byte[] 65536
        $answer = New-Object IO.MemoryStream
        do {
            $received = $socket.ReceiveAsync([ArraySegment[byte]]::new($buffer), $none).Result
            $answer.Write($buffer, 0, $received.Count)
        } while (-not $received.EndOfMessage)
        return [Text.Encoding]::UTF8.GetString($answer.ToArray()) | ConvertFrom-Json
    } finally {
        $socket.Dispose()
    }
}

# Removes the data folder of the last browser. Windows can keep the files of a browser locked for
# a short time after the browser stops, mostly when the computer is busy. So the removal tries
# again for up to 10 seconds.
function Remove-Data([string]$Data) {
    $deadline = [DateTime]::Now.AddSeconds(10)
    while (Test-Path $Data) {
        try {
            Remove-Item -Recurse -Force $Data -ErrorAction Stop
        } catch {
            if ([DateTime]::Now -ge $deadline) {
                throw
            }
            Start-Sleep -Milliseconds 200
        }
    }
}

# Gives the file URL of a page. PowerShell makes a relative URI of a path such as /home/a.html,
# and the AbsoluteUri of a relative URI is empty. So a path that starts with / gets its URL from
# its parts.
function Get-FileUrl([string]$Path) {
    if ($Path.StartsWith('/')) {
        $parts = $Path -split '/' | ForEach-Object { [Uri]::EscapeDataString($_) }
        return 'file://' + ($parts -join '/')
    }
    return ([Uri]$Path).AbsoluteUri
}

# Gives the last lines that the browser wrote to its error output, for a page with no result.
function Get-BrowserLog {
    try {
        $lines = @(Get-Content (Join-Path $out 'browser.log') -Tail 10 -ErrorAction Stop)
    } catch {
        return ''
    }
    return ($lines | Where-Object { $_.Trim() } | ForEach-Object { "`n$_" }) -join ''
}

# Saves a PNG picture of a test page whose body has the attribute data-picture, in
# target/web/pictures. The picture has the whole page, also the part below the window.
function Save-Picture([string]$Address, [string]$Page) {
    $expression = "document.body.hasAttribute('data-picture') ? [document.documentElement" +
        ".scrollWidth, document.documentElement.scrollHeight].join(' ') : ''"
    $answer = Send-DevTools $Address 'Runtime.evaluate' @{
        expression = $expression; returnByValue = $true
    }
    $size = [string]$answer.result.result.value
    if (-not $size) {
        return
    }
    $width, $height = $size -split ' ' | ForEach-Object { [int]$_ }
    $shot = Send-DevTools $Address 'Page.captureScreenshot' @{
        format = 'png'; captureBeyondViewport = $true
        clip = @{ x = 0; y = 0; width = $width; height = $height; scale = 1 }
    }
    $folder = Join-Path $out 'pictures'
    New-Item -ItemType Directory -Force $folder | Out-Null
    $name = [IO.Path]::GetFileNameWithoutExtension($Page) + '.png'
    [IO.File]::WriteAllBytes((Join-Path $folder $name), [Convert]::FromBase64String($shot.result.data))
}

# Opens a test page with no window and gives what <pre id="result"> shows when it starts with PASS
# or FAIL. The wait is in real time, because the module compiles and the fonts load on other
# threads of the browser.
function Get-Result([string]$Browser, [string]$Page, [string]$Data) {
    Remove-Data $Data
    $arguments = @(
        '--headless=new', '--disable-gpu', '--no-first-run', '--no-default-browser-check',
        "--user-data-dir=$Data", '--remote-debugging-port=0', (Get-FileUrl $Page)
    )
    # Linux machines of CI services often do not let Chrome make its sandbox. The pages of the
    # tests come from this repository.
    if ($env:CI -and (Get-Variable IsLinux -ValueOnly -ErrorAction SilentlyContinue)) {
        $arguments = @('--no-sandbox') + $arguments
    }
    $process = Start-Process -FilePath $Browser -ArgumentList $arguments -NoNewWindow -PassThru `
        -RedirectStandardOutput (Join-Path $out 'browser-out.log') `
        -RedirectStandardError (Join-Path $out 'browser.log')
    # Windows PowerShell 5.1 gives the exit code of a process that stopped only if the script read
    # its handle before.
    $null = $process.Handle
    $ports = Join-Path $Data 'DevToolsActivePort'
    $browser = $null
    # The step that the test waits for, and what the browser said last. A page with no result
    # names them in its fault.
    $step = 'the browser gives no DevTools port'
    $said = ''
    try {
        $deadline = [DateTime]::Now.AddSeconds(30)
        while ([DateTime]::Now -lt $deadline) {
            Start-Sleep -Milliseconds 100
            if (-not $browser) {
                if (-not (Test-Path $ports)) {
                    continue
                }
                $lines = @(Get-Content $ports)
                if ($lines.Count -lt 2) {
                    continue
                }
                $base = "127.0.0.1:$($lines[0])"
                $browser = "ws://$base$($lines[1])"
                $step = 'the browser shows no page of the test'
            }
            $expression = "(document.getElementById('result') || {}).textContent || ''"
            try {
                # PowerShell 5.1 gives the list as one object. Its variable gives the tabs one by
                # one to the pipe.
                $tabs = Invoke-RestMethod "http://$base/json/list"
                $tab = $tabs | Where-Object { $_.type -eq 'page' -and $_.url -like 'file:*' } |
                    Select-Object -First 1
                if (-not $tab) {
                    $pages = @($tabs | ForEach-Object { "$($_.type) $($_.url)" })
                    $said = "The browser shows $($pages.Count) pages. $($pages -join ', ')"
                    continue
                }
                $step = 'the page shows no result'
                $answer = Send-DevTools $tab.webSocketDebuggerUrl 'Runtime.evaluate' @{
                    expression = $expression; returnByValue = $true
                }
            } catch {
                # The browser is not ready for the question yet.
                $said = "The question to the browser failed. $($_.Exception.Message)"
                continue
            }
            $text = [string]$answer.result.result.value
            if ($text -match '^(PASS|FAIL)') {
                Save-Picture $tab.webSocketDebuggerUrl $Page
                return $text
            }
        }
        $fault = "FAIL`nnot ok $step in 30 seconds"
        if ($said) {
            $fault += "`n$said"
        }
        if ($process.HasExited) {
            $fault += "`nThe browser stopped with exit code $($process.ExitCode)."
        }
        return $fault + (Get-BrowserLog)
    } finally {
        if ($browser) {
            try {
                Send-DevTools $browser 'Browser.close' @{} | Out-Null
            } catch {
                # The browser closes before it answers.
            }
        }
        if (-not $process.WaitForExit(10000)) {
            Stop-Process -Id $process.Id -Force
            $process.WaitForExit(10000) | Out-Null
        }
    }
}

# Puts the Quarto extension in target/web/quarto, with the scripts of the viewer and the licenses,
# and zips its folder _extensions/genie, as quarto add wants it. The files of the zip have one
# fixed time, so the same files give the same zip. Gives the name of the zip.
function Build-Quarto([string]$Version) {
    $quarto = Join-Path $out 'quarto'
    if (Test-Path $quarto) {
        Remove-Item -Recurse -Force $quarto
    }
    Copy-Item -Recurse (Join-Path $root 'quarto') $quarto
    $extension = Join-Path $quarto '_extensions/genie'
    foreach ($name in 'genie.js', 'genie-wasm.js', 'genie-quarto.js') {
        Copy-Item (Join-Path $out $name) $extension
    }
    Copy-Item (Join-Path $root 'LICENSE') $extension
    Get-ChildItem (Join-Path $root 'crates/genie-web/fonts') -Filter '*-OFL.txt' |
        Copy-Item -Destination $extension
    $name = "genie-quarto-$Version.zip"
    $zip = Join-Path $out $name
    if (Test-Path $zip) {
        Remove-Item -Force $zip
    }
    Add-Type -AssemblyName System.IO.Compression
    $stream = [IO.File]::Open($zip, [IO.FileMode]::CreateNew)
    $archive = New-Object IO.Compression.ZipArchive($stream, [IO.Compression.ZipArchiveMode]::Create)
    try {
        foreach ($file in Get-ChildItem $extension -File | Sort-Object Name) {
            $entry = $archive.CreateEntry("_extensions/genie/$($file.Name)", [IO.Compression.CompressionLevel]::Optimal)
            $entry.LastWriteTime = New-Object DateTimeOffset(2000, 1, 1, 0, 0, 0, [TimeSpan]::Zero)
            $bytes = [IO.File]::ReadAllBytes($file.FullName)
            $writer = $entry.Open()
            try {
                $writer.Write($bytes, 0, $bytes.Length)
            } finally {
                $writer.Dispose()
            }
        }
    } finally {
        $archive.Dispose()
        $stream.Dispose()
    }
    return $name
}

# Shows the size of each file. Fails when a file is larger than its limit.
function Test-Sizes([string[]]$Names) {
    $large = @()
    foreach ($name in $Names) {
        $size = (Get-Item (Join-Path $out $name)).Length
        $limit = $limits[($name -replace '-\d.*\.zip$', '.zip')]
        '{0,-24} {1,12:N0} bytes, at most {2,10:N0}' -f $name, $size, $limit
        if ($size -gt $limit) {
            $large += $name
        }
    }
    if ($large.Count -gt 0) {
        throw "These files are larger than their limits. $($large -join ', ')"
    }
}

Push-Location $root
try {
    cargo build -p genie-web --target wasm32-unknown-unknown --profile web --locked
    if ($LASTEXITCODE -ne 0) {
        throw 'The WASM module did not build.'
    }
    New-Item -ItemType Directory -Force $out | Out-Null
    Copy-Item (Join-Path $root 'target/wasm32-unknown-unknown/web/genie_web.wasm') (Join-Path $out 'genie.wasm')
    foreach ($name in 'genie.js', 'genie-quarto.js') {
        Copy-Item (Join-Path $root "crates/genie-web/js/$name") (Join-Path $out $name)
    }
    $utf8 = New-Object Text.UTF8Encoding($false)
    $base64 = [Convert]::ToBase64String([IO.File]::ReadAllBytes((Join-Path $out 'genie.wasm')))
    [IO.File]::WriteAllText((Join-Path $out 'genie-wasm.js'), "window.genieWasm = '$base64';`n", $utf8)
    $version = (Select-String -Path (Join-Path $root 'Cargo.toml') -Pattern '^version = "(.+)"$' |
        Select-Object -First 1).Matches[0].Groups[1].Value
    $files += Build-Quarto $version
    $sums = foreach ($name in $files) {
        $hash = (Get-FileHash -Algorithm SHA256 (Join-Path $out $name)).Hash.ToLowerInvariant()
        "$hash  $name"
    }
    [IO.File]::WriteAllText((Join-Path $out 'SHA256SUMS'), ($sums -join "`n") + "`n", $utf8)
    Test-Sizes $files
    if (-not $Test) {
        return
    }
    $browser = Find-Browser
    "Browser: $browser"
    $tests = Join-Path $out 'test'
    if (Test-Path $tests) {
        Remove-Item -Recurse -Force $tests
    }
    Copy-Item -Recurse (Join-Path $root 'crates/genie-web/js/test') $tests
    # genie has the script of the reports in itself, so target/web gets it only for the tests.
    Copy-Item (Join-Path $root 'crates/genie-web/js/genie-report.js') (Join-Path $out 'genie-report.js')
    $pictures = Join-Path $out 'pictures'
    if (Test-Path $pictures) {
        Remove-Item -Recurse -Force $pictures
    }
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
    # The data folder of the last browser has no use after the tests. So target/web keeps only
    # the files that this script makes.
    Remove-Data $data
    if ($failed -gt 0) {
        throw "$failed test pages failed."
    }
    'All test pages passed.'
} finally {
    Pop-Location
}
