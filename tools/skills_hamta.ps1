# Hämtar skills från GitHub-repot fem-tools till Claude Code (~\.claude\skills).
# Ingen admin, ingen git, inget CLI, ingen Drive: bara en nedladdning av repot som zip.
# Skills hämtas ur .claude/skills/<namn>/ och plugins/*/skills/<namn>/ i repot.
# Bara mappar som skriptet självt har lagt dit (märkta med filen .fran-github) skrivs över.
#
# Kör:  powershell -ExecutionPolicy Bypass -File .\skills_hamta.ps1               (hämta nu)
#       powershell -ExecutionPolicy Bypass -File .\skills_hamta.ps1 -Autostart    (hämta nu och vid varje inloggning)
#       powershell -ExecutionPolicy Bypass -File .\skills_hamta.ps1 -TaBort       (ta bort hämtade skills och autostart)
param([switch]$Autostart, [switch]$TaBort, [string]$Repo = 'marcuslundh-gif/fem-tools', [string]$Gren = 'main')

$mal = Join-Path $HOME '.claude\skills'
$markor = '.fran-github'
$startfil = Join-Path ([Environment]::GetFolderPath('Startup')) 'claude-skills-hamta.cmd'
New-Item -ItemType Directory -Force -Path $mal | Out-Null

function Hamtade { Get-ChildItem $mal -Directory | Where-Object { Test-Path (Join-Path $_.FullName $markor) } }

if ($TaBort) {
  Hamtade | ForEach-Object { Remove-Item $_.FullName -Recurse -Force; Write-Host "Borttagen: $($_.Name)" }
  if (Test-Path $startfil) { Remove-Item $startfil; Write-Host 'Autostart borttagen.' }
  exit 0
}

# 1. Ladda ner repot som zip
$tmp = Join-Path $env:TEMP ('skills_' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $tmp | Out-Null
$zip = Join-Path $tmp 'repo.zip'
try {
  [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
  Invoke-WebRequest -UseBasicParsing "https://codeload.github.com/$Repo/zip/refs/heads/$Gren" -OutFile $zip
} catch { Write-Host "Når inte GitHub: $($_.Exception.Message)" -ForegroundColor Red; exit 1 }
Expand-Archive $zip -DestinationPath $tmp -Force
$rot = Get-ChildItem $tmp -Directory | Select-Object -First 1

# 2. Hitta skillmappar i repot
$kallor = @()
$kallor += Get-ChildItem (Join-Path $rot.FullName '.claude\skills') -Directory -ErrorAction SilentlyContinue
$kallor += Get-ChildItem (Join-Path $rot.FullName 'plugins') -Directory -ErrorAction SilentlyContinue |
  ForEach-Object { Get-ChildItem (Join-Path $_.FullName 'skills') -Directory -ErrorAction SilentlyContinue }
$kallor = $kallor | Where-Object { Test-Path (Join-Path $_.FullName 'SKILL.md') }

# 3. Kopiera in, skriv bara över egna mappar
$rad = @()
$namn = @()
foreach ($k in $kallor) {
  $dst = Join-Path $mal $k.Name
  $namn += $k.Name
  if ((Test-Path $dst) -and -not (Test-Path (Join-Path $dst $markor))) { $rad += "| $($k.Name) | hoppad: egen mapp med samma namn finns |"; continue }
  if (Test-Path $dst) { Remove-Item $dst -Recurse -Force }
  Copy-Item $k.FullName $dst -Recurse
  Set-Content (Join-Path $dst $markor) "$Repo@$Gren $(Get-Date -Format 'yyyy-MM-dd HH:mm')"
  $rad += "| $($k.Name) | uppdaterad |"
}
# Skills som tagits bort i repot tas bort här också
Hamtade | Where-Object { $namn -notcontains $_.Name } | ForEach-Object { Remove-Item $_.FullName -Recurse -Force; $rad += "| $($_.Name) | borttagen (finns inte i repot) |" }
Remove-Item $tmp -Recurse -Force

# 4. Autostart vid inloggning (Autostart-mappen, ingen admin)
if ($Autostart) {
  $self = $MyInvocation.MyCommand.Path
  Set-Content $startfil "@powershell -NoProfile -WindowStyle Hidden -ExecutionPolicy Bypass -File `"$self`"" -Encoding ASCII
  $rad += "| (autostart) | hämtar vid varje inloggning |"
}

# 5. Rapport
$test = Join-Path $mal 'synktest\SKILL.md'
$ver = if (Test-Path $test) { (Select-String -Path $test -Pattern 'SYNKTEST-VERSION').Line } else { 'synktest saknas' }
$text = "**Skills från GitHub**`n`n| Skill | Status |`n| :--- | :--- |`n" + ($rad -join "`n") + "`n`n$ver"
Write-Host $text
try { $text | Set-Clipboard } catch {}
Write-Host 'Rapporten ligger i urklipp. Testa: ny Code-session i Claude-appen, skriv "synktest".'
