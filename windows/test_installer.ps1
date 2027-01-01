# Installs out\Longstone_*_Setup.exe, uses the application, updates over it and uninstalls it.
# Run on GitHub by .github\workflows\installer.yml; it installs into this account's own program folder.
$ErrorActionPreference = 'Stop'
$setup = (Get-Item out\Longstone_*_Setup.exe).FullName
$version = [regex]::Match($setup, 'Longstone_([\d.]+)_Setup').Groups[1].Value
$app = Join-Path $env:LOCALAPPDATA 'Programs\Longstone'
$exe = Join-Path $app 'Longstone.exe'
$desktop = Join-Path ([Environment]::GetFolderPath('Desktop')) 'Longstone.lnk'
$menu = Join-Path ([Environment]::GetFolderPath('Programs')) 'Longstone\Longstone.lnk'

function Check($ok, $what) { if (-not $ok) { throw "FAILED: $what" }; Write-Host "ok: $what" }
function RunSetup($more) {
    $p = Start-Process $setup -ArgumentList (@('/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART') + $more) -PassThru -Wait
    return $p.ExitCode
}
function WaitForWindow($seconds) {
    for ($i = 0; $i -lt $seconds; $i++) {
        $p = Get-Process Longstone -ErrorAction SilentlyContinue | Where-Object { $_.MainWindowTitle -like "Longstone ${version}:*" } | Select-Object -First 1
        if ($p) { return $p }
        Start-Sleep 1
    }
    return $null
}
function CloseLongstone($p) {
    [void]$p.CloseMainWindow()
    if (-not $p.WaitForExit(30000)) { throw 'FAILED: Longstone did not close' }
}

Write-Host '--- install'
Check ((RunSetup '/TASKS=desktopicon') -eq 0) 'installed without administrator rights'
Check (Test-Path $exe) 'the application is in the user''s own program folder'
Check (Test-Path $desktop) 'desktop shortcut'
Check (Test-Path $menu) 'Start menu shortcut'
Check (Test-Path "$app\_internal\licences\READ ME.txt") 'licences included'
Check (-not (Get-ChildItem $app -Recurse -Include '*VirtualKeyboard*', '*Qml*', '*mysql*')) 'no GPL-only or unused parts of Qt'

$released = (Get-FileHash $exe).Hash

Write-Host '--- analyse a pattern with the installed application'
$ex = "$app\examples"
$p = Start-Process $exe -ArgumentList 'analyse', "`"$ex\SYNTHETIC_CeO2_Lvol34nm.xy`"", '--profile', "`"$ex\SYNTHETIC_LaB6_profile.json`"", '-o', "`"$PWD\installed_results`"", '--figure-formats', 'pdf', 'tiff', 'png', 'svg', 'eps' -PassThru -Wait
Check ($p.ExitCode -eq 0) 'the analysis ran'
foreach ($f in 'pdf', 'tiff', 'png', 'svg', 'eps') {
    Check (@(Get-ChildItem installed_results\figures -Filter "*_hw.$f").Count -eq 1) "a figure was saved as $f"
}
Check ((Get-Content installed_results\SYNTHETIC_CeO2_Lvol34nm_report.txt -Raw -Encoding utf8) -match '34\.0 ± 0\.3 nm') 'the size is 34.0 ± 0.3 nm'

Write-Host '--- start it as a user would, and try to install over it while it is open'
Start-Process $desktop
$p = WaitForWindow 90
Check ($null -ne $p) 'the window opened from the desktop shortcut'
Start-Sleep 3
Add-Type -AssemblyName System.Windows.Forms, System.Drawing
$screen = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds
$picture = New-Object System.Drawing.Bitmap $screen.Width, $screen.Height
[System.Drawing.Graphics]::FromImage($picture).CopyFromScreen($screen.Location, [System.Drawing.Point]::Empty, $screen.Size)
$picture.Save("$PWD\window.png")
Check ((RunSetup @()) -ne 0) 'the installer refuses while Longstone is open'
Check (-not $p.HasExited) 'and leaves it open'
CloseLongstone $p

Write-Host '--- update, as the Update button does'
New-Item "$app\_internal\left_over_from_before.txt" -ItemType File | Out-Null
New-Item "$app\examples\my_results.csv" -ItemType File | Out-Null
$before = Get-Date
# An "older" copy (windows\rehearse_update.py) stands in for the installed one. It asks a stand-in for GitHub on
# this machine, downloads the real installer from it, checks it, closes and runs it.
Copy-Item rehearsal\Longstone\* $app -Recurse -Force
Check ((Get-FileHash $exe).Hash -ne $released) 'the older copy is in place'
$server = Start-Process python -ArgumentList 'windows\rehearse_update.py', "`"$setup`"" -PassThru
Start-Sleep 3
Start-Process $exe
for ($i = 0; $i -lt 240 -and ((Get-FileHash $exe -ErrorAction SilentlyContinue).Hash -ne $released); $i++) { Start-Sleep 1 }
Check ((Get-FileHash $exe).Hash -eq $released) 'the older copy replaced itself with the released one'
$p = WaitForWindow 120
Stop-Process $server
Check ($null -ne $p) 'the new version started by itself'
Check ($p.StartTime -gt $before) 'and is a new process'
Check (-not (Test-Path "$app\_internal\left_over_from_before.txt")) 'the old libraries were removed'
Check (Test-Path "$app\examples\my_results.csv") 'results saved among the examples were kept'
Check (Test-Path $desktop) 'the desktop shortcut was kept'
Check (@(Get-ChildItem (Split-Path $menu)).Count -eq 1) 'one Start menu entry, not two'
CloseLongstone $p

Write-Host '--- the installed application knows how it was installed, and asks GitHub'
$p = Start-Process $exe -ArgumentList 'check-updates', '-o', "`"$PWD\update_check.txt`"" -PassThru -Wait
Get-Content update_check.txt
if ($p.ExitCode -ne 0) { Write-Host '::warning::GitHub did not answer the update check (its limit is shared between these machines)' }
Check ((Get-Content update_check.txt -Raw) -match 'installed as: installer') 'it takes the Update button'

Write-Host '--- uninstall'
Start-Process "$app\unins000.exe" -ArgumentList '/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART' -Wait
for ($i = 0; $i -lt 30 -and (Test-Path $exe); $i++) { Start-Sleep 1 }
Check (-not (Test-Path $exe)) 'the application is gone'
Check (-not (Test-Path $desktop)) 'the desktop shortcut is gone'
Check (-not (Test-Path $menu)) 'the Start menu entry is gone'
Write-Host 'All installer checks passed.'
